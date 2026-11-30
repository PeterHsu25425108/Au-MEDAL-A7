// CFET (imec A7 3.5T DR) tracks, pin points, graph pruning, power taps and GDS.
// See include/cfet.hpp for the model; numbers come from the config's "cfet"
// section (CFET_DoubleRow/tools/a7_aumedal_config.py writes it from the spec).
#include "cfet.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include "solve.hpp"

namespace aumedal {

namespace {

using Arr = std::array<long, 3>;
using Rect = std::array<double, 4>;

const nlohmann::json& C(const Config& cfg) { return cfg.specs.at("cfet"); }
long cl(const Config& cfg, const char* k) { return C(cfg).at(k).get<long>(); }
std::vector<long> cv(const Config& cfg, const char* k) { return C(cfg).at(k).get<std::vector<long>>(); }

bool is_dummy(const std::string& n) { return n == DUMMY_NET; }
bool is_vdd(const Config& cfg, const std::string& n) { return n == cfg.power_net; }
bool is_vss(const Config& cfg, const std::string& n) { return n == cfg.ground_net; }
bool is_supply(const Config& cfg, const std::string& n) { return is_vdd(cfg, n) || is_vss(cfg, n); }

long nrows(const Config& cfg) { return cl(cfg, "rows"); }
long row_h(const Config& cfg) { return cl(cfg, "row_height"); }
long cell_h(const Config& cfg) { return nrows(cfg) * row_h(cfg); }
// Row r's copy of a row-A y coordinate (odd rows are mirrored).
long ry(const Config& cfg, long r, long y_a) {
    const long base = (r / 2) * 2 * row_h(cfg);
    return (r % 2) ? base + 2 * row_h(cfg) - y_a : base + y_a;
}
std::vector<long> rys(const Config& cfg, long r, const std::vector<long>& ya) {
    std::vector<long> out;
    for (long y : ya) out.push_back(ry(cfg, r, y));
    std::sort(out.begin(), out.end());
    return out;
}
// The centreline (MRW / middle M0 track) between row r and its mirror partner.
long centre_y(const Config& cfg, long r) { return (r / 2) * 2 * row_h(cfg) + row_h(cfg); }

int zi(const Config& cfg, const char* layer) { return cfg.routing_layer_index(layer); }
long colx(const Config& cfg, long xi) { return xi * cl(cfg, "column_pitch"); }

std::vector<long> all_m0_signal(const Config& cfg) {
    std::vector<long> ys;
    for (long r = 0; r < nrows(cfg); ++r)
        for (long y : rys(cfg, r, cv(cfg, "m0_signal_y"))) ys.push_back(y);
    std::sort(ys.begin(), ys.end());
    return ys;
}
std::vector<long> all_centres(const Config& cfg) {
    std::set<long> s;
    for (long r = 0; r < nrows(cfg); ++r) s.insert(centre_y(cfg, r));
    return {s.begin(), s.end()};
}

}  // namespace

bool cfet_flag(const Config& cfg, const char* k) { return C(cfg).value(k, false); }
// Columns that carry routing nodes: the interior ones, plus the two cell-edge gate
// columns when cfet.route_edge_columns is set (the thesis ILP router allowed them;
// the edge M1 track is shared with the abutting cell).
long first_col(const Config& cfg) { return cfet_flag(cfg, "route_edge_columns") ? 0 : 1; }
long last_col_excl(const Config& cfg, long ncols) { return cfet_flag(cfg, "route_edge_columns") ? ncols : ncols - 1; }
bool is_cfet(const Config& cfg) { return cfg.specs.value("technology", std::string()) == "cfet_a7"; }

long cfet_edge_m0_cost(const Config& cfg) {
    if (!is_cfet(cfg) || !cfet_flag(cfg, "route_edge_columns")) return 0;
    return C(cfg).value("edge_column_m0_cost", 0L);
}
long cfet_mid_track_cost(const Config& cfg, std::set<long>& ys) {
    ys.clear();
    if (!is_cfet(cfg)) return 0;
    const long c = C(cfg).value("mid_track_cost", 0L);
    if (c > 0) for (long y : all_centres(cfg)) ys.insert(y);
    return c;
}
std::set<long> cfet_edge_column_xs(const Config& cfg, const RoutingGraph& g) {
    std::set<long> xs;
    if (!is_cfet(cfg) || !cfet_flag(cfg, "route_edge_columns")) return xs;
    const auto& L = cfg.routing_layers;
    const auto it = std::find(L.begin(), L.end(), "M0");
    if (it == L.end()) return xs;
    const long zm0 = it - L.begin();
    long lo = std::numeric_limits<long>::max(), hi = std::numeric_limits<long>::min();
    for (const auto& n : g.nodes) if (n[2] == zm0) { lo = std::min(lo, n[0]); hi = std::max(hi, n[0]); }
    if (lo <= hi) { xs.insert(lo); xs.insert(hi); }
    return xs;
}
std::set<long> cfet_edge_xs(const Config& cfg, const std::vector<long>& xs) {
    std::set<long> out;
    if (!is_cfet(cfg) || !cfet_flag(cfg, "route_edge_columns") || xs.empty()) return out;
    out.insert(*std::min_element(xs.begin(), xs.end()));
    out.insert(*std::max_element(xs.begin(), xs.end()));
    return out;
}
long cfet_count_edge_m0(const Config& cfg, const RoutingGraph& g,
                        const std::vector<std::pair<std::array<long, 3>, std::array<long, 3>>>& metals) {
    const std::set<long> xs = cfet_edge_column_xs(cfg, g);
    if (xs.empty()) return 0;
    const auto& L = cfg.routing_layers;
    const long zm0 = std::find(L.begin(), L.end(), "M0") - L.begin();
    long n = 0;
    for (const auto& e : metals)
        if (e.first[2] == zm0 && e.second[2] == zm0 && (xs.count(e.first[0]) || xs.count(e.second[0]))) ++n;
    return n;
}

namespace {
// Column-exact net order of one row: an edge dummy gate, then each device's
// D, G, S with consecutive devices sharing the S/D column (the placement
// lists them abutted), a "dummy" device being one empty gate column, and an
// edge dummy gate. Unlike compute_net_orders nothing is stripped or inserted,
// so the two rows of a DR cell stay column-aligned as placed.
NetOrders row_order(const std::vector<Mosfet>& n, const std::vector<Mosfet>& p) {
    NetOrders no;
    auto push = [&](const std::string& a, const std::string& b) {
        no.n_net.push_back(a); no.p_net.push_back(b); no.n_fins.push_back(0); no.p_fins.push_back(0);
    };
    push(DUMMY_NET, DUMMY_NET);
    for (size_t i = 0; i < n.size(); ++i) {
        const Mosfet& a = n[i];
        const Mosfet& b = p[i];
        if (no.n_net.size() == 1) push(a.drain, b.drain);
        else {
            std::string& ln = no.n_net.back();
            std::string& lp = no.p_net.back();
            auto fits = [](const std::string& last, const std::string& d) {
                return last == d || last == DUMMY_NET || d == DUMMY_NET;
            };
            if (!fits(ln, a.drain) || !fits(lp, b.drain))
                throw std::runtime_error("cfet placement: column " + std::to_string(i) +
                                         " does not abut the previous one (" + ln + "/" + lp + " vs " +
                                         a.drain + "/" + b.drain + "); insert a dummy column");
            if (a.drain != DUMMY_NET) ln = a.drain;
            if (b.drain != DUMMY_NET) lp = b.drain;
        }
        push(a.gate, b.gate);
        push(a.source, b.source);
    }
    push(DUMMY_NET, DUMMY_NET);
    return no;
}
}  // namespace

CfetRows cfet_rows(const Config& cfg, const Circuit& circ) {
    CfetRows out;
    const long R = nrows(cfg);
    if ((long)circ.row_nfets.size() > R)
        throw std::runtime_error("placement uses more rows than the config's cfet.rows");
    for (long r = 0; r < R; ++r) {
        NetOrders no;
        if (r < (long)circ.row_nfets.size() && !circ.row_nfets[r].empty())
            no = row_order(circ.row_nfets[r], circ.row_pfets[r]);
        out.rows.push_back(no);
        out.ncols = std::max(out.ncols, (long)no.n_net.size());
    }
    if (out.ncols == 0) throw std::runtime_error("placement has no device");
    for (auto& no : out.rows) {
        if (no.n_net.empty()) { no.n_net = {DUMMY_NET}; no.p_net = {DUMMY_NET}; no.n_fins = {0}; no.p_fins = {0}; }
        while ((long)no.n_net.size() < out.ncols) {
            no.n_net.push_back(DUMMY_NET); no.p_net.push_back(DUMMY_NET);
            no.n_fins.push_back(0); no.p_fins.push_back(0);
        }
    }
    return out;
}

CfetTracks cfet_tracks(const Config& cfg, const CfetRows& rows) {
    CfetTracks t;
    const int L = (int)cfg.routing_layers.size();
    t.x.assign(L, {}); t.y.assign(L, {}); t.ext_pin_y.assign(L, {});
    // Interior columns only: the cell-edge columns are shared with the neighbour.
    std::vector<long> xs;
    for (long xi = first_col(cfg); xi < last_col_excl(cfg, rows.ncols); ++xi) xs.push_back(colx(cfg, xi));

    std::vector<long> m0 = all_m0_signal(cfg);
    for (long c : all_centres(cfg)) m0.push_back(c);
    std::sort(m0.begin(), m0.end());

    std::vector<long> bm0, bmd;
    for (long r = 0; r < nrows(cfg); ++r)
        for (long y : rys(cfg, r, cv(cfg, "bm0_signal_y"))) bm0.push_back(y);
    std::sort(bm0.begin(), bm0.end());
    bmd = bm0;
    for (long c : all_centres(cfg)) bmd.push_back(c);
    std::sort(bmd.begin(), bmd.end());

    std::vector<long> m2 = cv(cfg, "m2_y");
    std::set<long> m1s(m0.begin(), m0.end());
    m1s.insert(m2.begin(), m2.end());
    std::vector<long> m1(m1s.begin(), m1s.end());

    for (int z = 0; z < L; ++z) {
        const std::string& l = cfg.routing_layers[z];
        t.x[z] = xs;
        if (l == "BM0") t.y[z] = bm0;
        else if (l == "BMD") t.y[z] = bmd;
        else if (l == "MD" || l == "GATE" || l == "M0") t.y[z] = m0;
        else if (l == "M1") t.y[z] = m1;
        else if (l == "M2") t.y[z] = m2;
        else throw std::runtime_error("cfet: unknown routing layer " + l);
    }
    return t;
}

namespace {

struct NetBuilder {
    const Config& cfg;
    const Circuit& circ;
    std::map<std::string, Net> nets;
    std::vector<std::string> order;

    Net& net(const std::string& name) {
        auto it = nets.find(name);
        if (it == nets.end()) {
            Net n;
            n.name = name;
            n.is_power = false;
            n.is_ext_pin = circ.ext_pins.count(name) > 0;
            order.push_back(name);
            it = nets.emplace(name, std::move(n)).first;
        }
        return it->second;
    }
    void pin(const std::string& name, long term, long x, const std::vector<long>& ys, int z) {
        Pin p; p.term = term;
        for (long y : ys) p.points.push_back({x, y, z});
        net(name).pins.push_back(std::move(p));
    }
};

}  // namespace

std::vector<Net> cfet_net_points(const Config& cfg, const Circuit& circ, const CfetRows& rows) {
    NetBuilder b{cfg, circ, {}, {}};
    const int zg = zi(cfg, "GATE"), zmd = zi(cfg, "MD"), zbmd = zi(cfg, "BMD");
    for (long r = 0; r < nrows(cfg); ++r) {
        const NetOrders& no = rows.rows[r];
        const std::vector<long> sig = rys(cfg, r, cv(cfg, "m0_signal_y"));
        const std::vector<long> bsig = rys(cfg, r, cv(cfg, "bm0_signal_y"));
        for (long xi = 0; xi < rows.ncols; ++xi) {
            const std::string& n = no.n_net[xi];
            const std::string& p = no.p_net[xi];
            const long x = colx(cfg, xi);
            if (xi % 2 == 0) {                       // gate column
                if (is_dummy(n) && is_dummy(p)) continue;
                if (!is_dummy(n) && !is_dummy(p) && n != p)
                    throw std::runtime_error("cfet: n/p gate nets differ in a column (" + n + " / " + p + ")");
                const std::string g = is_dummy(n) ? p : n;
                if (is_supply(cfg, g)) throw std::runtime_error("cfet: gate tied to a supply is not supported (" + g + ")");
                b.pin(g, TERM_GATE, x, sig, zg);
            } else {                                 // S/D column
                if (!is_dummy(n)) {
                    if (is_vdd(cfg, n)) throw std::runtime_error("cfet: nFET S/D on " + n + " is not supported");
                    if (!is_vss(cfg, n)) b.pin(n, TERM_SD, x, sig, zmd);
                }
                if (!is_dummy(p)) {
                    if (is_vss(cfg, p)) throw std::runtime_error("cfet: pFET S/D on " + p + " is not supported");
                    if (!is_vdd(cfg, p)) b.pin(p, TERM_SD, x, bsig, zbmd);
                }
            }
        }
    }
    // Debugging aid: CFET_ONLY_NETS=a,b,c routes only those nets, to find a
    // set of nets that cannot route together. The contacts and gates of the
    // other nets stay in the layout as obstacles (cfet_prune_graph).
    std::set<std::string> only;
    if (const char* e = std::getenv("CFET_ONLY_NETS")) {
        std::string cur;
        for (const char* c = e;; ++c) {
            if (*c == ',' || *c == 0) { if (!cur.empty()) only.insert(cur); cur.clear(); if (!*c) break; }
            else cur += *c;
        }
    }
    std::vector<Net> out;
    for (const auto& name : b.order)
        if (only.empty() || only.count(name)) out.push_back(b.nets.at(name));
    return out;
}

void cfet_prune_graph(const Config& cfg, const CfetRows& rows, const std::vector<Net>& nets,
                      RoutingGraph& g) {
    // A signal net missing from `nets` (CFET_ONLY_NETS) is not routed: its MD,
    // BMD and GATE shapes get no nodes, so no other net can run through them.
    // With every net listed this changes nothing.
    std::set<std::string> routed;
    for (const Net& n : nets) routed.insert(n.name);
    const int zg = zi(cfg, "GATE"), zmd = zi(cfg, "MD"), zbmd = zi(cfg, "BMD");
    // Which rows (by y) a coordinate belongs to; centreline belongs to both of its rows.
    auto row_of = [&](long y) { return std::min(nrows(cfg) - 1, y / row_h(cfg)); };
    // Allowed MOL nodes.
    std::set<Arr> ok;
    for (long r = 0; r < nrows(cfg); ++r) {
        const NetOrders& no = rows.rows[r];
        const std::vector<long> sig = rys(cfg, r, cv(cfg, "m0_signal_y"));
        const std::vector<long> bsig = rys(cfg, r, cv(cfg, "bm0_signal_y"));
        const long c = centre_y(cfg, r);
        // cfet.route_dummy_contacts: the MD / BMD (and MRW) of a column whose device
        // in that tier is a dummy are free routing resources (the thesis ILP router
        // let any net use them). Power-tap contacts stay reserved.
        const bool dummy_ok = cfet_flag(cfg, "route_dummy_contacts");
        for (long xi = first_col(cfg); xi < last_col_excl(cfg, rows.ncols); ++xi) {
            const long x = colx(cfg, xi);
            const std::string& n = no.n_net[xi];
            const std::string& p = no.p_net[xi];
            if (xi % 2 == 0) {
                if (is_dummy(n) && is_dummy(p)) continue;
                if (!routed.count(is_dummy(n) ? p : n)) continue;
                for (long y : sig) ok.insert({x, y, zg});
            } else {
                const bool n_sig = (!is_dummy(n) && !is_supply(cfg, n) && routed.count(n)) || (dummy_ok && is_dummy(n));
                const bool p_sig = (!is_dummy(p) && !is_supply(cfg, p) && routed.count(p)) || (dummy_ok && is_dummy(p));
                if (n_sig) { for (long y : sig) ok.insert({x, y, zmd}); ok.insert({x, c, zmd}); }
                if (p_sig) {
                    for (long y : bsig) ok.insert({x, y, zbmd});
                    ok.insert({x, c, zbmd});
                    ok.insert({x, c, zmd});          // MRW top, reachable through the MRW
                }
            }
        }
    }
    auto mol = [&](const Arr& a) { return a[2] == zg || a[2] == zmd || a[2] == zbmd; };
    std::set<std::pair<Arr, Arr>> kept;
    for (const auto& e : g.edges) {
        const Arr& a = e.first; const Arr& b = e.second;
        if (mol(a) && !ok.count(a)) continue;
        if (mol(b) && !ok.count(b)) continue;
        if (a[2] == b[2] && a[2] == zg && row_of(a[1]) != row_of(b[1])) continue;   // gate cut at the centreline
        kept.insert(e);
    }
    g.edges.swap(kept);
    g.nodes.clear();
    for (const auto& e : g.edges) { g.nodes.insert(e.first); g.nodes.insert(e.second); }
}

void cfet_add_ext_pin_points(std::vector<Net>& nets, const Config& cfg,
                             const std::vector<std::vector<long>>& x_points, long tolerance) {
    // Pin sites (spec §9, decision 2026-11-15): any M0 track including the
    // middle one, and M1 where it crosses an M0 track. The lexicographic
    // objective (M1 and V0 are minimised before M0) keeps pins on M0 whenever
    // an M0 pin fits. Never BM0: PnR cannot route it.
    const int z0 = zi(cfg, "M0"), z1 = zi(cfg, "M1");
    if (z0 < 0) return;
    std::vector<long> ys = all_m0_signal(cfg);
    for (long c : all_centres(cfg)) ys.push_back(c);
    for (Net& n : nets) {
        if (!n.is_ext_pin || n.is_power || n.pins.empty()) continue;
        long mn = std::numeric_limits<long>::max(), mx = std::numeric_limits<long>::min();
        for (const Pin& p : n.pins)
            for (const Point& pt : p.points) { mn = std::min(mn, pt.x); mx = std::max(mx, pt.x); }
        mn -= (long)(tolerance * cfg.x_unit);
        mx += (long)(tolerance * cfg.x_unit);
        Pin ext; ext.term = TERM_EXT_PIN;
        for (int z : {z0, z1}) {
            if (z < 0 || z >= (int)x_points.size()) continue;
            // With ensure_access_points a pin must be on M0 (every M0 shape of the net
            // is pin, spec 9 [DD 11-17]); its access point is then on M1. An M1 pin
            // would need an M2 access point, which is not modelled.
            if (z == z1 && cfg.option.value("ensure_access_points", false)) continue;
            for (long x : x_points[z])
                if (mn <= x && x <= mx)
                    for (long y : ys) ext.points.push_back({x, y, z});
        }
        if (!ext.points.empty()) n.pins.push_back(std::move(ext));
    }
}

// ------------------------------------------------------------------ GDS
namespace {

void put16(std::vector<uint8_t>& b, uint16_t v) { b.push_back(v >> 8); b.push_back(v & 0xFF); }
void put32(std::vector<uint8_t>& b, int32_t v) {
    uint32_t u = (uint32_t)v;
    b.push_back(u >> 24); b.push_back((u >> 16) & 0xFF); b.push_back((u >> 8) & 0xFF); b.push_back(u & 0xFF);
}
void put_real8(std::vector<uint8_t>& b, double v) {
    if (v == 0.0) { for (int i = 0; i < 8; ++i) b.push_back(0); return; }
    uint64_t sign = 0;
    if (v < 0) { sign = 1; v = -v; }
    int exp = 64;
    while (v >= 1.0) { v /= 16.0; ++exp; }
    while (v < 1.0 / 16.0) { v *= 16.0; --exp; }
    uint64_t mant = (uint64_t)(v * 72057594037927936.0);
    uint64_t r = (sign << 63) | ((uint64_t)(exp & 0x7F) << 56) | (mant & 0x00FFFFFFFFFFFFFFULL);
    for (int i = 7; i >= 0; --i) b.push_back((r >> (i * 8)) & 0xFF);
}
void record(std::ofstream& f, uint16_t token, const std::vector<uint8_t>& data) {
    std::vector<uint8_t> h;
    put16(h, (uint16_t)(4 + data.size()));
    put16(h, token);
    f.write((const char*)h.data(), h.size());
    if (!data.empty()) f.write((const char*)data.data(), data.size());
}
std::vector<uint8_t> str_data(const std::string& s) {
    std::vector<uint8_t> d(s.begin(), s.end());
    if (d.size() & 1) d.push_back(0);
    return d;
}

struct Label { std::string text; double x, y; std::string layer; };

struct Shapes {
    std::map<std::string, std::vector<Rect>> rects;
    std::vector<Label> labels;
    void add(const std::string& l, double x0, double y0, double x1, double y1) {
        rects[l].push_back({std::min(x0, x1), std::min(y0, y1), std::max(x0, x1), std::max(y0, y1)});
    }
};

// Drawn via size (x, y). VG and VD are both the cut layer VGD in the routing model.
std::vector<long> via_size(const Config& cfg, const char* v) {
    const std::string n = (std::string(v) == "VG" || std::string(v) == "VD") ? "VGD" : v;
    return {cfg.via_wx(n), cfg.via_wy(n)};
}

}  // namespace

void cfet_write_gds(const std::string& path, const std::string& cell_name, const Config& cfg,
                    const RoutingResult& res, const CfetRows& rows) {
    Shapes S;
    const long R = nrows(cfg), H = cell_h(cfg), W = colx(cfg, rows.ncols - 1);
    const long enc = cl(cfg, "enclosure");
    const std::vector<long> gy = cv(cfg, "gate_y"), sy = cv(cfg, "sheet_y"), ky = cv(cfg, "contact_y");
    const long gw = cl(cfg, "gate_width"), kw = cl(cfg, "contact_width");
    const long cover = cl(cfg, "mrw_cover_y");                 // row-A y the extended contact reaches
    const std::vector<long> mrw = via_size(cfg, "MRW");
    const auto& layers = cfg.routing_layers;
    auto lname = [&](long z) { return layers[z]; };
    const int zg = zi(cfg, "GATE"), zmd = zi(cfg, "MD"), zbmd = zi(cfg, "BMD"), zm0 = zi(cfg, "M0");
    const int zbm0 = zi(cfg, "BM0");

    // Which contacts/vias the solution uses.
    std::set<std::pair<Arr, Arr>> used(res.metals.begin(), res.metals.end());
    auto has = [&](const Arr& a, const Arr& b) { return used.count(a < b ? std::make_pair(a, b) : std::make_pair(b, a)) > 0; };

    // ---- fixed geometry
    S.add("BOUNDARY", 0, 0, W, H);
    const long m0r = cl(cfg, "m0_rail_half"), bm0r = cl(cfg, "bm0_rail_half");
    for (long k = 0; k <= R; k += 2) {                          // edge rails on y = 0 (and y = H for DR)
        const long y = k * row_h(cfg);                           // (clipped at the boundary below, spec §10)
        S.add("M0", 0, y - m0r, W, y + m0r);
        S.add("BM0", 0, y - bm0r, W, y + bm0r);
        S.labels.push_back({cfg.ground_net, W / 2.0, y == 0 ? m0r / 2.0 : H - m0r / 2.0, "M0"});   // inside the cell,
        S.labels.push_back({cfg.power_net, W / 2.0, y == 0 ? bm0r / 2.0 : H - bm0r / 2.0, "BM0"}); // apart from each other
    }
    for (long c : all_centres(cfg)) {                          // centreline backside VSS (hDR: on the top edge)
        S.add("BM0", 0, c - bm0r, W, c + bm0r);
        S.labels.push_back({cfg.ground_net, W / 2.0, c == H ? H - bm0r / 2.0 : (double)c, "BM0"});
    }

    for (long r = 0; r < R; ++r) {
        const NetOrders& no = rows.rows[r];
        bool any = false;
        for (long xi = 0; xi < rows.ncols; ++xi) any |= !is_dummy(no.n_net[xi]) || !is_dummy(no.p_net[xi]);
        // gates
        for (long xi = 0; xi < rows.ncols; xi += 2) {
            const bool edge = (xi == 0 || xi == rows.ncols - 1);
            if (!any && !edge) continue;
            const double x = colx(cfg, xi);
            S.add("GATE", x - gw / 2.0, ry(cfg, r, gy[0]), x + gw / 2.0, ry(cfg, r, gy[1]));
        }
        // sheets: one per run of columns with a device in that tier
        for (int tier = 0; tier < 2; ++tier) {
            const auto& nets = tier ? no.p_net : no.n_net;
            const char* layer = tier ? "PSHEET" : "NSHEET";
            long xi = 1;
            while (xi < rows.ncols) {
                if (xi % 2 == 0 && !is_dummy(nets[xi])) {
                    long a = xi, b = xi;
                    while (b + 2 < rows.ncols && !is_dummy(nets[b + 2])) b += 2;
                    S.add(layer, colx(cfg, a - 1) - kw / 2.0, ry(cfg, r, sy[0]), colx(cfg, b + 1) + kw / 2.0, ry(cfg, r, sy[1]));
                    xi = b + 1;
                }
                ++xi;
            }
        }
        // S/D contacts and power taps
        const long c = centre_y(cfg, r);
        for (long xi = 1; xi < rows.ncols; xi += 2) {
            const long x = colx(cfg, xi);
            for (int tier = 0; tier < 2; ++tier) {
                const std::string& net = tier ? no.p_net[xi] : no.n_net[xi];
                const char* layer = tier ? "BMD" : "MD";
                const int z = tier ? zbmd : zmd;
                long lo = ky[0], hi = ky[1];                     // row-A coordinates
                if (is_supply(cfg, net)) lo = cl(cfg, tier ? "bmd_tap_y" : "md_tap_y");
                const std::vector<long> pins = tier ? rys(cfg, r, cv(cfg, "bm0_signal_y")) : rys(cfg, r, cv(cfg, "m0_signal_y"));
                bool ext = false;
                for (long y : pins) ext |= has({x, y, z}, {x, c, z});
                if (is_dummy(net)) {                             // a dummy contact is drawn only when a net routes through it
                    bool used = false;
                    for (const auto& e : res.metals)
                        for (const Arr* a : {&e.first, &e.second})
                            if ((*a)[2] == z && (*a)[0] == x && ((*a)[1] == c || std::find(pins.begin(), pins.end(), (*a)[1]) != pins.end())) used = true;
                    if (!used) continue;
                }
                if (ext) hi = cover;
                // An MD that carries a VD up to the middle M0 track without an MRW
                // extends just far enough to enclose that VD (enclosure along y).
                if (ext && !tier && has({x, c, zmd}, {x, c, zm0}))
                    hi = std::max(hi, row_h(cfg) + via_size(cfg, "VD")[1] / 2 + enc);
                S.add(layer, x - kw / 2.0, ry(cfg, r, lo), x + kw / 2.0, ry(cfg, r, hi));
                if (is_supply(cfg, net)) {
                    const long rail = ry(cfg, r, 0);
                    const std::vector<long> v = via_size(cfg, tier ? "BVD" : "VD");
                    S.add(tier ? "BVD" : "VD", x - v[0] / 2.0, rail - v[1] / 2.0, x + v[0] / 2.0, rail + v[1] / 2.0);
                }
            }
        }
    }

    // ---- MRW: only where the solution uses the BMD <-> MD via at the centreline.
    // A mirrored MD/MD or BMD/BMD merge needs no MRW (Kukner meeting 2026-09-30,
    // 17:04), and a VD from an extended MD to the middle M0 track lands on the MD.
    {
        std::set<std::pair<long, long>> mrw_at;
        for (const auto& e : res.metals) {
            const int za = e.first[2], zb = e.second[2];
            if ((za == zbmd && zb == zmd) || (za == zmd && zb == zbmd)) mrw_at.insert({e.first[0], e.first[1]});
        }
        for (const auto& xy : mrw_at)
            S.add("MRW", xy.first - mrw[0] / 2.0, xy.second - mrw[1] / 2.0, xy.first + mrw[0] / 2.0, xy.second + mrw[1] / 2.0);
    }

    // ---- routed wires: merge used in-layer edges into straight segments
    std::map<long, std::vector<std::pair<Arr, Arr>>> by_z;
    std::set<Arr> via_lo, via_hi;   // nodes with a via below / above
    for (const auto& e : res.metals) {
        if (e.first[2] == e.second[2]) by_z[e.first[2]].push_back(e);
        else {
            const Arr& lo = e.first[2] < e.second[2] ? e.first : e.second;
            const Arr& hi = e.first[2] < e.second[2] ? e.second : e.first;
            via_hi.insert(lo); via_lo.insert(hi);
            const std::string a = lname(lo[2]), b = lname(hi[2]);
            const double x = lo[0], y = lo[1];
            std::string v;
            if (a == "BM0" && b == "BMD") v = "BVD";
            else if (a == "BMD" && b == "MD") v = "MRW";
            else if (a == "MD" && b == "M0") v = "VD";
            else if (a == "GATE" && b == "M0") v = "VG";
            else if (a == "M0" && b == "M1") v = "V0";
            else if (a == "M1" && b == "M2") v = "V1";
            else throw std::runtime_error("cfet gds: unexpected via " + a + "-" + b);
            const std::vector<long> s = via_size(cfg, v.c_str());
            if (v != "MRW") S.add(v, x - s[0] / 2.0, y - s[1] / 2.0, x + s[0] / 2.0, y + s[1] / 2.0);
        }
    }
    // How far a wire reaches past its end node: the via's half length plus the
    // enclosure, at least half the node size of Au-MEDAL's model (extension / 2),
    // which its minimum-length and tip-to-tip constraints assume.
    auto via_reach = [&](const Arr& n, bool horizontal) -> double {
        const std::string l = lname(n[2]);
        double best = cfg.rules.at("extension").at(l).get<double>() / 2.0;
        auto take = [&](const char* v) {
            const std::vector<long> s = via_size(cfg, v);
            best = std::max(best, (horizontal ? s[0] : s[1]) / 2.0 + enc);
        };
        if (via_lo.count(n)) {
            if (l == "M0") take("VD");                // VG and VD are the same size
            else if (l == "M1") take("V0");
            else if (l == "M2") take("V1");
            else if (l == "BMD") take("BVD");
        }
        if (via_hi.count(n)) {
            if (l == "M0") take("V0");
            else if (l == "M1") take("V1");
            else if (l == "BM0") take("BVD");
        }
        return best;
    };
    const std::map<std::string, long> width = C(cfg).at("wire_width").get<std::map<std::string, long>>();
    const long mid_w = cl(cfg, "m0_middle_width");
    std::set<long> centres;
    for (long c : all_centres(cfg)) centres.insert(c);
    std::set<Arr> wired;   // nodes covered by a drawn wire
    for (auto& kv : by_z) {
        const long z = kv.first;
        const std::string l = lname(z);
        if (z == zg || z == zmd || z == zbmd) continue;            // contacts drawn above
        const int dir = cfg.routing_directions[z];
        const bool horiz = (dir == HORIZONTAL);
        // union-find over nodes on straight runs
        std::map<Arr, std::vector<Arr>> adj;
        for (const auto& e : kv.second) { adj[e.first].push_back(e.second); adj[e.second].push_back(e.first); }
        std::set<Arr> seen;
        for (const auto& st : adj) {
            if (seen.count(st.first)) continue;
            std::vector<Arr> comp, stack{st.first};
            while (!stack.empty()) {
                Arr a = stack.back(); stack.pop_back();
                if (!seen.insert(a).second) continue;
                comp.push_back(a);
                for (const Arr& b : adj[a]) if (!seen.count(b)) stack.push_back(b);
            }
            std::sort(comp.begin(), comp.end(), [&](const Arr& a, const Arr& b) { return horiz ? a[0] < b[0] : a[1] < b[1]; });
            const Arr& a = comp.front(); const Arr& b = comp.back();
            for (const Arr& n : comp) wired.insert(n);
            long w = width.at(l);
            if (l == "M0" && centres.count(a[1])) w = mid_w;
            if (horiz)
                S.add(l, a[0] - via_reach(a, true), a[1] - w / 2.0, b[0] + via_reach(b, true), a[1] + w / 2.0);
            else
                S.add(l, a[0] - w / 2.0, a[1] - via_reach(a, false), a[0] + w / 2.0, b[1] + via_reach(b, false));
        }
    }
    // Landing pads for vias on a routing-layer node that carries no wire (via stacks).
    for (const std::set<Arr>* vs : {&via_lo, &via_hi})
        for (const Arr& n : *vs) {
            const std::string l = lname(n[2]);
            if (wired.count(n) || n[2] == zg || n[2] == zmd || n[2] == zbmd) continue;
            const int dir = cfg.routing_directions[n[2]];
            const bool horiz = (dir == HORIZONTAL);
            long w = width.at(l);
            if (l == "M0" && centres.count(n[1])) w = mid_w;
            const double reach = via_reach(n, horiz);
            if (horiz) S.add(l, n[0] - reach, n[1] - w / 2.0, n[0] + reach, n[1] + w / 2.0);
            else S.add(l, n[0] - w / 2.0, n[1] - reach, n[0] + w / 2.0, n[1] + reach);
        }
    (void)zm0; (void)zbm0;

    // ---- pin labels: one node per external net, on a pin site of
    // cfet_add_ext_pin_points (spec 9): an M0 signal track first, else the
    // middle M0 track, else M1 where it crosses an M0 track. A net whose only
    // frontside M0 is the middle track used to get no label at all.
    {
        std::set<long> sig, mid;
        for (long y : all_m0_signal(cfg)) sig.insert(y);
        for (long c : all_centres(cfg)) mid.insert(c);
        const int z0 = zi(cfg, "M0"), z1 = zi(cfg, "M1");
        auto rank = [&](const Arr& n) -> int {          // lower is better, -1 = not a pin site
            if (n[2] == z0 && sig.count(n[1])) return 0;
            if (n[2] == z0 && mid.count(n[1])) return 1;
            if (z1 >= 0 && n[2] == z1 && (sig.count(n[1]) || mid.count(n[1]))) return 2;
            return -1;
        };
        std::map<std::string, std::pair<int, Arr>> best;
        for (const auto& ne : res.net_edges) {
            for (const Arr* n : {&ne.second.first, &ne.second.second}) {
                const int r = rank(*n);
                if (r < 0) continue;
                auto it = best.find(ne.first);
                if (it == best.end() || r < it->second.first) best[ne.first] = {r, *n};
            }
        }
        for (const auto& kv : best)
            if (res.ext_nets.count(kv.first))
                S.labels.push_back({kv.first, (double)kv.second.second[0], (double)kv.second.second[1],
                                    kv.second.first == 2 ? "M1" : "M0"});
    }

    // ---- half-shapes (spec §10): rails, MRW and middle-M0 pieces that straddle a cell
    // edge shared with the neighbour are clipped at the boundary, so abutting cells add up
    // to the whole shape. Contacts, taps and vias (MD, BMD, VD, BVD, ...) stay whole.
    for (const char* l : {"M0", "BM0", "MRW"}) {
        auto it = S.rects.find(l);
        if (it == S.rects.end()) continue;
        for (Rect& r : it->second) { r[1] = std::max<double>(r[1], 0); r[3] = std::min<double>(r[3], H); }
    }

    // ---- write
    const auto& lm = cfg.specs.at("layer_map");
    const double unit_nm = C(cfg).at("unit_nm").get<double>();
    const double dbu_nm = cfg.gds_database_unit_nm;
    const double scale = unit_nm / dbu_nm;
    std::ofstream f(path, std::ios::binary);
    { std::vector<uint8_t> d; put16(d, 600); record(f, 0x0002, d); }
    { std::vector<uint8_t> d; for (int i = 0; i < 12; ++i) put16(d, 0); record(f, 0x0102, d); }
    record(f, 0x0206, str_data(cell_name));
    { std::vector<uint8_t> d; put_real8(d, dbu_nm / 1000.0); put_real8(d, dbu_nm * 1e-9); record(f, 0x0305, d); }
    { std::vector<uint8_t> d; for (int i = 0; i < 12; ++i) put16(d, 0); record(f, 0x0502, d); }
    record(f, 0x0606, str_data(cell_name));
    for (const auto& kv : S.rects) {
        const int gl = lm.at(kv.first).get<int>();
        for (const Rect& r : kv.second) {
            record(f, 0x0800, {});
            { std::vector<uint8_t> d; put16(d, (uint16_t)gl); record(f, 0x0D02, d); }
            { std::vector<uint8_t> d; put16(d, 0); record(f, 0x0E02, d); }
            { std::vector<uint8_t> d;
              const int32_t lx = (int32_t)std::lround(r[0] * scale), ly = (int32_t)std::lround(r[1] * scale);
              const int32_t ux = (int32_t)std::lround(r[2] * scale), uy = (int32_t)std::lround(r[3] * scale);
              put32(d, lx); put32(d, ly); put32(d, ux); put32(d, ly); put32(d, ux); put32(d, uy);
              put32(d, lx); put32(d, uy); put32(d, lx); put32(d, ly); record(f, 0x1003, d); }
            record(f, 0x1100, {});
        }
    }
    for (const Label& lb : S.labels) {
        record(f, 0x0C00, {});
        { std::vector<uint8_t> d; put16(d, (uint16_t)lm.at(lb.layer).get<int>()); record(f, 0x0D02, d); }
        { std::vector<uint8_t> d; put16(d, 0); record(f, 0x1602, d); }
        { std::vector<uint8_t> d; put32(d, (int32_t)std::lround(lb.x * scale)); put32(d, (int32_t)std::lround(lb.y * scale)); record(f, 0x1003, d); }
        record(f, 0x1906, str_data(lb.text));
        record(f, 0x1100, {});
    }
    record(f, 0x0700, {});
    record(f, 0x0400, {});
    f.close();

    // ---- hDR edge constraints (spec §8): an hDR cell (one row) has the MRW row and the
    // middle M0 track on its top edge, shared with the cell above. Every MRW slot and
    // middle-M0 piece it uses is listed as an x interval in nm, <cell>.edge.json next to
    // the GDS, so PnR can keep the cell above off them. In the GDS these shapes are the
    // lower halves, clipped at the edge (top at y = H).
    if (R == 1) {
        std::string stem = path;
        if (stem.size() > 4 && stem.compare(stem.size() - 4, 4, ".gds") == 0) stem.resize(stem.size() - 4);
        std::ofstream e(stem + ".edge.json");
        const long c = centre_y(cfg, 0);
        auto ivs = [&](const char* l) {
            std::vector<std::pair<double, double>> v;
            auto it = S.rects.find(l);
            if (it != S.rects.end())
                for (const Rect& r : it->second)
                    if (r[1] < c && r[3] >= c) v.push_back({r[0] * unit_nm, r[2] * unit_nm});
            std::sort(v.begin(), v.end());
            std::string s = "[";
            for (size_t i = 0; i < v.size(); ++i) {
                char b[64];
                std::snprintf(b, sizeof b, "%s[%g, %g]", i ? ", " : "", v[i].first, v[i].second);
                s += b;
            }
            return s + "]";
        };
        e << "{\n  \"cell\": \"" << cell_name << "\",\n  \"edge_y_nm\": " << c * unit_nm
          << ",\n  \"mrw\": " << ivs("MRW") << ",\n  \"middle_m0\": " << ivs("M0") << "\n}\n";
    }
}

}  // namespace aumedal

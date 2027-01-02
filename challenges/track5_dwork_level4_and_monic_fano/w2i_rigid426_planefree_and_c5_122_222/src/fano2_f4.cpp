// fano2_f4.cpp
// Certificate that a sextic fourfold X = V(F) over F_13 contains no 2-plane over the algebraic closure.
//
// Every 2-plane of P^5 is the row space of a unique 3x6 matrix in reduced row echelon form; the 20
// pivot patterns (p0 < p1 < p2) give a disjoint cover of Gr(3,6) by affine cells with 9 - ... free
// entries. Writing x = s*row0 + t*row1 + u*row2, F(x) = sum c_ijk s^i t^j u^k and the plane lies in X
// iff all 28 coefficients c_ijk (polynomials in the free entries) vanish. By the weak Nullstellensatz
// the cell contains no plane over F_13-bar iff 1 lies in the ideal of the 28 coefficients. We decide
// this with an F4 Groebner basis computation (degrevlex) that stops as soon as a row reduces to the
// constant 1; every row is a polynomial multiple of a generator or an ideal element, and all
// arithmetic is exact mod 13, so reaching the constant 1 is a proof that 1 is in the ideal.
//
// Ported from the Wave 2g seed test_fano2_gb.cpp. Change that matters for soundness: the seed
// accumulated row operations in uint16_t and reduced only entries >= 32768 every 4000 operations,
// so an entry could wrap modulo 2^16 (65536 = 3 mod 13) and corrupt the mod-13 value. Here the
// accumulator is uint32_t: each operation adds at most 12*12 = 144 and a row sees at most ncols
// operations, so entries stay below 13 + 144 * ncols < 2^32 for ncols < 29,000,000 (checked).
//
// Usage: fano2_f4 --witness W.json [--scramble SEED] [--control plane13|plane3|none] [--threads N]
//                 [--out result.json]
#include "ff13.hpp"
#include "quadsurf.hpp"

#include <atomic>
#include <chrono>
#include <iostream>
#include <random>
#include <unordered_map>
#include <unordered_set>

using namespace h41;

using M9 = std::array<uint8_t, 9>;

static inline uint64_t pack9(const M9& e) {
    uint64_t deg = 0;
    for (int i = 0; i < 9; ++i) deg += e[i];
    uint64_t k = (deg << 54);
    for (int i = 0; i < 9; ++i) k |= (uint64_t(63 - e[i]) << (6 * i));
    return k;
}
static constexpr uint64_t ONE_KEY = (63ULL << 0) | (63ULL << 6) | (63ULL << 12) | (63ULL << 18) | (63ULL << 24) |
                                    (63ULL << 30) | (63ULL << 36) | (63ULL << 42) | (63ULL << 48);
static inline int64_t delta9(const M9& sh) { return static_cast<int64_t>(pack9(sh)) - static_cast<int64_t>(ONE_KEY); }
static inline M9 unpack9(uint64_t k) {
    M9 e{};
    for (int i = 0; i < 9; ++i) e[i] = static_cast<uint8_t>(63 - ((k >> (6 * i)) & 63ULL));
    return e;
}
static inline int deg9(uint64_t k) { return static_cast<int>(k >> 54); }
static inline uint16_t supp9(const M9& a) { uint16_t s = 0; for (int i = 0; i < 9; ++i) if (a[i]) s |= static_cast<uint16_t>(1u << i); return s; }
static inline bool divides9(const M9& a, const M9& b) { for (int i = 0; i < 9; ++i) if (a[i] > b[i]) return false; return true; }
static inline M9 lcm9(const M9& a, const M9& b) { M9 r{}; for (int i = 0; i < 9; ++i) r[i] = std::max(a[i], b[i]); return r; }

struct Poly9 {
    std::vector<std::pair<uint64_t, uint8_t>> t;   // descending keys
    M9 lm{};
    uint16_t supp = 0;
    int deg = -1;
    void normalize() {
        std::sort(t.begin(), t.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
        size_t w = 0;
        for (size_t i = 0; i < t.size();) {
            uint64_t k = t[i].first;
            int s = 0;
            while (i < t.size() && t[i].first == k) { s += t[i].second; ++i; }
            s %= 13;
            if (s) t[w++] = {k, static_cast<uint8_t>(s)};
        }
        t.resize(w);
        if (t.empty()) { deg = -1; lm = {}; supp = 0; return; }
        int iv = INV13[t[0].second];
        for (auto& [k, c] : t) c = static_cast<uint8_t>((c * iv) % 13);
        lm = unpack9(t[0].first);
        supp = supp9(lm);
        deg = deg9(t[0].first);
    }
};

// Generators of the Fano-2 incidence ideal on the cell with pivots (p0, p1, p2).
static std::vector<Poly9> cell_generators(const Sextic& F, int p0, int p1, int p2, int& nvars) {
    const auto& M6 = mons()[6];
    bool is_piv[6]{};
    is_piv[p0] = is_piv[p1] = is_piv[p2] = true;
    int piv_col[3] = {p0, p1, p2};
    int var_of[3][6];
    for (int r = 0; r < 3; ++r) for (int c = 0; c < 6; ++c) var_of[r][c] = -1;
    int nv = 0;
    for (int r = 2; r >= 0; --r)
        for (int c = piv_col[r] + 1; c < 6; ++c)
            if (!is_piv[c]) var_of[r][c] = nv++;
    nvars = nv;
    // Polynomials in (s,t,u) with coefficients in F_13[vars]; key of (s,t,u)-monomial = 49 i + 7 j + k.
    using CoeffPoly = std::unordered_map<uint64_t, int>;
    using STU = std::map<int, CoeffPoly>;
    auto mul = [](const STU& A, const STU& B) {
        STU R;
        for (const auto& [ka, ma] : A)
            for (const auto& [kb, mb] : B) {
                auto& dst = R[ka + kb];
                for (const auto& [pa, va] : ma) if (va % 13) {
                    int64_t da = static_cast<int64_t>(pa) - static_cast<int64_t>(ONE_KEY);
                    for (const auto& [pb, vb] : mb) if (vb % 13) {
                        uint64_t pr = static_cast<uint64_t>(static_cast<int64_t>(pb) + da);
                        dst[pr] = (dst[pr] + (va % 13) * (vb % 13)) % 13;
                    }
                }
            }
        return R;
    };
    STU col_lin[6];
    for (int col = 0; col < 6; ++col)
        for (int r = 0; r < 3; ++r) {
            int key = (r == 0) ? 49 : ((r == 1) ? 7 : 1);
            if (piv_col[r] == col) col_lin[col][key][ONE_KEY] = 1;
            else if (var_of[r][col] >= 0) { M9 e{}; e[var_of[r][col]] = 1; col_lin[col][key][pack9(e)] = 1; }
        }
    std::vector<std::array<STU, 7>> pw(6);
    for (int col = 0; col < 6; ++col) {
        pw[col][0][0][ONE_KEY] = 1;
        for (int e = 1; e <= 6; ++e) pw[col][e] = mul(pw[col][e - 1], col_lin[col]);
    }
    std::map<int, CoeffPoly> acc;
    for (int mi = 0; mi < 462; ++mi) {
        int fc = md(F[mi]);
        if (!fc) continue;
        const auto& m = M6[mi];
        STU term;
        bool first = true;
        for (int col = 0; col < 6; ++col) if (m[col] > 0) {
            if (first) { term = pw[col][m[col]]; first = false; }
            else term = mul(term, pw[col][m[col]]);
        }
        for (const auto& [k, mp] : term) {
            auto& dst = acc[k];
            for (const auto& [pm, v] : mp) if (v % 13) dst[pm] = (dst[pm] + fc * (v % 13)) % 13;
        }
    }
    std::vector<Poly9> gens;
    for (int i = 6; i >= 0; --i)
        for (int j = 6 - i; j >= 0; --j) {
            int k = 6 - i - j;
            Poly9 p;
            auto it = acc.find(i * 49 + j * 7 + k);
            if (it != acc.end()) for (const auto& [pm, v] : it->second) if (v % 13) p.t.push_back({pm, static_cast<uint8_t>(v % 13)});
            p.normalize();
            if (!p.t.empty()) gens.push_back(std::move(p));
        }
    return gens;
}

struct F4Stats { size_t max_cols = 0; int max_deg = 0; size_t rows_total = 0; };

// Returns true iff a row reduces to the constant 1 (then 1 is in the ideal). Returns false when the
// Groebner basis computation completes without producing 1 (then V(ideal) is nonempty).
static bool f4_unit(std::vector<Poly9> gens, F4Stats& st) {
    for (const auto& g : gens) if (g.deg == 0) return true;
    if (gens.empty()) return false;
    std::vector<Poly9> G;
    std::vector<int> minG;
    struct Pair { int i, j; M9 lcm; uint64_t lk; uint16_t ls; int deg; bool cop; };
    std::vector<Pair> P;
    auto add_to_G = [&](Poly9 p) {
        int idx = static_cast<int>(G.size());
        std::vector<Pair> cand;
        for (int i : minG) {
            M9 L = lcm9(G[i].lm, p.lm);
            uint64_t lk = pack9(L);
            cand.push_back({i, idx, L, lk, static_cast<uint16_t>(G[i].supp | p.supp), deg9(lk), (G[i].supp & p.supp) == 0});
        }
        std::vector<Pair> kept;
        for (const auto& pr : P) {
            if ((p.supp & ~pr.ls) == 0 && divides9(p.lm, pr.lcm) && lcm9(G[pr.i].lm, p.lm) != pr.lcm && lcm9(G[pr.j].lm, p.lm) != pr.lcm) continue;
            kept.push_back(pr);
        }
        P.swap(kept);
        std::sort(cand.begin(), cand.end(), [](const Pair& a, const Pair& b) { return a.lk != b.lk ? a.lk < b.lk : a.cop > b.cop; });
        std::vector<Pair> surv;
        for (const auto& c : cand) {
            bool dom = false;
            for (const auto& s : surv)
                if (s.deg <= c.deg && (s.ls & ~c.ls) == 0 && divides9(s.lcm, c.lcm)) { dom = true; break; }
            if (!dom) surv.push_back(c);
        }
        for (const auto& pr : surv) if (!pr.cop) P.push_back(pr);
        size_t w = 0;
        for (size_t k = 0; k < minG.size(); ++k) {
            int gi = minG[k];
            if (p.deg <= G[gi].deg && (p.supp & ~G[gi].supp) == 0 && divides9(p.lm, G[gi].lm)) continue;
            minG[w++] = gi;
        }
        minG.resize(w);
        minG.push_back(idx);
        G.push_back(std::move(p));
    };
    auto run_matrix = [&](std::vector<Poly9>& rows_in, bool& hit_one) -> std::vector<Poly9> {
        hit_one = false;
        std::unordered_set<uint64_t> mons_set, done;
        std::vector<uint64_t> queue;
        for (const auto& r : rows_in) for (const auto& [k, c] : r.t) if (mons_set.insert(k).second) queue.push_back(k);
        std::vector<Poly9> rows = std::move(rows_in);
        for (size_t qh = 0; qh < queue.size(); ++qh) {
            uint64_t km = queue[qh];
            int dm = deg9(km);
            M9 m = unpack9(km);
            uint16_t sm = supp9(m);
            int best = -1;
            for (int gi : minG)
                if (G[gi].deg <= dm && (G[gi].supp & ~sm) == 0 && divides9(G[gi].lm, m)) { best = gi; break; }
            if (best >= 0 && done.insert(km).second) {
                M9 sh{};
                for (int v = 0; v < 9; ++v) sh[v] = static_cast<uint8_t>(m[v] - G[best].lm[v]);
                int64_t d = delta9(sh);
                Poly9 s;
                s.t.reserve(G[best].t.size());
                for (const auto& [gk, gc] : G[best].t) {
                    uint64_t nk = static_cast<uint64_t>(static_cast<int64_t>(gk) + d);
                    s.t.push_back({nk, gc});
                    if (mons_set.insert(nk).second) queue.push_back(nk);
                }
                rows.push_back(std::move(s));
            }
        }
        std::vector<uint64_t> cols(mons_set.begin(), mons_set.end());
        std::sort(cols.begin(), cols.end(), std::greater<uint64_t>());
        size_t nc = cols.size();
        if (nc >= 29000000) throw std::runtime_error("F4 matrix too wide for the uint32 accumulator bound");
        st.max_cols = std::max(st.max_cols, nc);
        st.rows_total += rows.size();
        if (!cols.empty()) st.max_deg = std::max(st.max_deg, deg9(cols[0]));
        std::unordered_map<uint64_t, uint32_t> col_of;
        col_of.reserve(nc * 2 + 16);
        for (size_t c = 0; c < nc; ++c) col_of[cols[c]] = static_cast<uint32_t>(c);
        struct IRow { uint32_t lead; std::vector<std::pair<uint32_t, uint8_t>> t; };
        std::vector<IRow> irows;
        irows.reserve(rows.size());
        for (const auto& pr : rows) {
            if (pr.t.empty()) continue;
            IRow ir;
            for (const auto& [k, c] : pr.t) ir.t.push_back({col_of[k], c});
            ir.lead = ir.t[0].first;
            irows.push_back(std::move(ir));
        }
        std::sort(irows.begin(), irows.end(), [](const IRow& a, const IRow& b) { return a.lead != b.lead ? a.lead < b.lead : a.t.size() < b.t.size(); });
        struct Piv { bool dense = false; std::vector<std::pair<uint32_t, uint8_t>> sp; std::vector<uint8_t> dn; };
        std::vector<Piv> piv(nc);
        std::vector<uint8_t> has(nc, 0);
        std::vector<uint32_t> new_piv;
        std::vector<uint32_t> buf(nc, 0);
        size_t dense_thresh = std::max<size_t>(128, nc / 12);
        auto reduce_into_buf = [&](size_t start) -> int {
            int lead = -1;
            for (size_t col = start; col < nc; ++col) {
                uint32_t raw = buf[col];
                if (!raw) continue;
                uint32_t val = raw % 13u;
                if (!val) { buf[col] = 0; continue; }
                if (has[col]) {
                    buf[col] = 0;
                    uint32_t mult = 13u - val;
                    const auto& pr = piv[col];
                    if (pr.dense) {
                        const uint8_t* src = pr.dn.data();
                        uint32_t* dst = buf.data() + col;
                        size_t len = nc - col;
                        for (size_t j = 1; j < len; ++j) dst[j] += mult * src[j];
                    } else {
                        for (size_t k = 1; k < pr.sp.size(); ++k) buf[pr.sp[k].first] += mult * pr.sp[k].second;
                    }
                } else {
                    buf[col] = val;
                    if (lead < 0) lead = static_cast<int>(col);
                }
            }
            return lead;
        };
        auto store_pivot = [&](uint32_t lc, bool normalize) {
            uint32_t iv = normalize ? static_cast<uint32_t>(INV13[buf[lc] % 13]) : 1u;
            size_t nnz = 0;
            for (size_t c = lc; c < nc; ++c) if (buf[c]) { buf[c] = ((buf[c] % 13u) * iv) % 13u; if (buf[c]) ++nnz; }
            Piv pv;
            if (nnz >= dense_thresh) {
                pv.dense = true;
                pv.dn.resize(nc - lc);
                for (size_t c = lc; c < nc; ++c) { pv.dn[c - lc] = static_cast<uint8_t>(buf[c]); buf[c] = 0; }
            } else {
                for (size_t c = lc; c < nc; ++c) if (buf[c]) { pv.sp.push_back({static_cast<uint32_t>(c), static_cast<uint8_t>(buf[c])}); buf[c] = 0; }
            }
            piv[lc] = std::move(pv);
        };
        for (const auto& ir : irows) {
            if (!has[ir.lead]) {
                uint32_t lc = ir.lead;
                if (cols[lc] == ONE_KEY) { hit_one = true; return {}; }
                int iv = INV13[ir.t[0].second];
                Piv pv;
                for (const auto& [c, v] : ir.t) pv.sp.push_back({c, static_cast<uint8_t>((v * iv) % 13)});
                has[lc] = 1;
                if (!done.count(cols[lc])) new_piv.push_back(lc);
                piv[lc] = std::move(pv);
                continue;
            }
            for (const auto& [c, v] : ir.t) buf[c] = v;
            int lead = reduce_into_buf(ir.lead);
            if (lead >= 0) {
                uint32_t lc = static_cast<uint32_t>(lead);
                if (cols[lc] == ONE_KEY) { hit_one = true; return {}; }
                store_pivot(lc, true);
                has[lc] = 1;
                if (!done.count(cols[lc])) new_piv.push_back(lc);
            }
        }
        std::sort(new_piv.begin(), new_piv.end());
        std::vector<Poly9> out;
        for (int idx = static_cast<int>(new_piv.size()) - 1; idx >= 0; --idx) {
            uint32_t pc = new_piv[idx];
            if (piv[pc].dense) { for (size_t j = 0; j < piv[pc].dn.size(); ++j) buf[pc + j] = piv[pc].dn[j]; }
            else { for (const auto& [c, v] : piv[pc].sp) buf[c] = v; }
            uint32_t lead_val = buf[pc];
            buf[pc] = 0;
            (void)reduce_into_buf(pc + 1);
            buf[pc] = lead_val;
            Poly9 np;
            for (size_t c = pc; c < nc; ++c) if (buf[c]) { uint8_t v = static_cast<uint8_t>(buf[c] % 13u); buf[c] = v; if (v) np.t.push_back({cols[c], v}); }
            store_pivot(pc, false);
            np.lm = unpack9(cols[pc]);
            np.supp = supp9(np.lm);
            np.deg = deg9(cols[pc]);
            out.push_back(std::move(np));
        }
        return out;
    };
    bool hit = false;
    auto init = run_matrix(gens, hit);
    if (hit) return true;
    std::sort(init.begin(), init.end(), [](const Poly9& a, const Poly9& b) { return a.t[0].first < b.t[0].first; });
    for (auto& p : init) add_to_G(std::move(p));
    while (!P.empty()) {
        int dmin = P[0].deg;
        for (const auto& pr : P) dmin = std::min(dmin, pr.deg);
        std::vector<Pair> batch, rest;
        for (const auto& pr : P) (pr.deg == dmin ? batch : rest).push_back(pr);
        P.swap(rest);
        std::unordered_set<uint64_t> sched;
        std::vector<Poly9> rows;
        for (const auto& pr : batch)
            for (int idx : {pr.i, pr.j}) {
                M9 sh{};
                for (int v = 0; v < 9; ++v) sh[v] = static_cast<uint8_t>(pr.lcm[v] - G[idx].lm[v]);
                uint64_t key = (pack9(sh) & 0x00FFFFFFFFFFFFFFULL) ^ (uint64_t(idx) << 54);
                if (!sched.insert(key).second) continue;
                int64_t d = delta9(sh);
                Poly9 sp;
                for (const auto& [gk, gc] : G[idx].t) sp.t.push_back({static_cast<uint64_t>(static_cast<int64_t>(gk) + d), gc});
                rows.push_back(std::move(sp));
            }
        auto np = run_matrix(rows, hit);
        if (hit) return true;
        std::sort(np.begin(), np.end(), [](const Poly9& a, const Poly9& b) { return a.t[0].first < b.t[0].first; });
        for (auto& p : np) add_to_G(std::move(p));
    }
    return false;
}

// F(g y) for g in GL_6(F_13): substitute x_i = sum_j g_ij y_j.
static Sextic substitute(const Sextic& F, const std::array<std::array<int, 6>, 6>& g) {
    const auto& M = mons();
    // powers of linear forms as dense vectors
    std::vector<std::vector<std::vector<int>>> pw(6, std::vector<std::vector<int>>(7));
    for (int i = 0; i < 6; ++i) {
        pw[i][0] = {1};
        for (int e = 1; e <= 6; ++e) {
            const auto& Md = M[e - 1];
            std::vector<int> out(M[e].size(), 0);
            for (size_t b = 0; b < Md.size(); ++b) {
                int c = pw[i][e - 1][b];
                if (!c) continue;
                for (int j = 0; j < 6; ++j) if (g[i][j]) { Mon m = Md[b]; m[j] += 1; int id = mon_index(m); out[id] = (out[id] + c * g[i][j]) % 13; }
            }
            pw[i][e] = out;
        }
    }
    Sextic R{};
    const auto& M6 = M[6];
    for (int t = 0; t < 462; ++t) {
        int c = md(F[t]);
        if (!c) continue;
        std::vector<int> cur = {1};
        int cd = 0;
        for (int i = 0; i < 6; ++i) {
            int e = M6[t][i];
            if (!e) continue;
            const auto& A = pw[i][e];
            std::vector<int> nxt(M[cd + e].size(), 0);
            for (size_t a = 0; a < cur.size(); ++a) if (cur[a])
                for (size_t b = 0; b < A.size(); ++b) if (A[b]) {
                    Mon m = mon_mul(M[cd][a], M[e][b]);
                    int id = mon_index(m);
                    nxt[id] = (nxt[id] + cur[a] * A[b]) % 13;
                }
            cur = std::move(nxt);
            cd += e;
        }
        for (int i = 0; i < 462; ++i) R[i] = (R[i] + c * cur[i]) % 13;
    }
    return R;
}

static std::array<std::array<int, 6>, 6> random_gl6(std::mt19937& rng) {
    while (true) {
        std::array<std::array<int, 6>, 6> g{};
        for (auto& r : g) for (auto& x : r) x = 1 + static_cast<int>(rng() % 12);   // dense: all entries nonzero
        std::vector<std::vector<int>> A(6, std::vector<int>(6));
        for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) A[i][j] = g[i][j];
        if (rank13(A) == 6) return g;
    }
}

// Planted planes live in the 6-variable Schubert cell with pivots (1,2,3): rows e1 + a e4 + b e5,
// e2 + c e4 + d e5, e3 + e e4 + f e5, i.e. the plane {x0 = 0, x4 = a x1 + c x2 + e x3, x5 = b x1 + d x2 + f x3}.
static std::array<std::array<FP3, 6>, 3> cell123_plane_forms(const std::array<FP3, 6>& af) {
    std::array<std::array<FP3, 6>, 3> L{};
    L[0][0] = {1, 0, 0};
    L[1][4] = {1, 0, 0}; L[1][1] = neg(af[0]); L[1][2] = neg(af[2]); L[1][3] = neg(af[4]);
    L[2][5] = {1, 0, 0}; L[2][1] = neg(af[1]); L[2][2] = neg(af[3]); L[2][3] = neg(af[5]);
    return L;
}
// F' = l1 A + l2 B + l3 C with random quintics A, B, C and the F_13 plane above.
static Sextic planted_plane_sextic(std::mt19937& rng) {
    std::array<FP3, 6> af;
    for (auto& x : af) x = FP3::k(static_cast<int>(rng() % 13));
    auto L = cell123_plane_forms(af);
    Sextic F{};
    const auto& M5 = mons()[5];
    for (int v = 0; v < 3; ++v)
        for (size_t b = 0; b < M5.size(); ++b) {
            int c = static_cast<int>(rng() % 13);
            if (!c) continue;
            for (int k = 0; k < 6; ++k) if (!L[v][k].is_zero()) {
                Mon m = M5[b]; m[k] += 1;
                int id = mon_index(m);
                F[id] = (F[id] + c * L[v][k].c0) % 13;
            }
        }
    return F;
}

// Sextic containing a Galois orbit of three conjugate F_{13^3}-planes: sum_k Norm(l_k) * C_k where
// l_1, l_2, l_3 are F_{13^3}-linear forms cutting a non-rational plane and C_k are random F_13-cubics.
static Sextic planted_fp3_planes_sextic(std::mt19937& rng, std::array<std::array<FP3, 6>, 3>& ell) {
    std::array<FP3, 6> af;
    for (auto& x : af) x = FP3::from_id(static_cast<int>(rng() % 2197));
    af[0] = {static_cast<int>(rng() % 13), 1 + static_cast<int>(rng() % 12), static_cast<int>(rng() % 13)};   // force a non-rational plane
    ell = cell123_plane_forms(af);
    const auto& M = mons();
    auto norm_form = [&](const std::array<FP3, 6>& l) {
        // product l * sigma(l) * sigma^2(l) as a cubic over F_{13^3}; result has F_13 coefficients.
        std::vector<FP3> cur(1, FP3{1, 0, 0});
        int cd = 0;
        for (int k = 0; k < 3; ++k) {
            std::vector<FP3> nxt(M[cd + 1].size());
            for (size_t a = 0; a < cur.size(); ++a) if (!cur[a].is_zero())
                for (int j = 0; j < 6; ++j) {
                    FP3 lj = frob(l[j], k);
                    if (lj.is_zero()) continue;
                    Mon m = M[cd][a]; m[j] += 1;
                    int id = mon_index(m);
                    nxt[id] = add(nxt[id], mul(cur[a], lj));
                }
            cur = std::move(nxt);
            ++cd;
        }
        return cur;
    };
    Sextic F{};
    for (int k = 0; k < 3; ++k) {
        auto N = norm_form(ell[k]);
        for (size_t a = 0; a < N.size(); ++a) if (!N[a].is_f13()) throw std::runtime_error("norm form not rational");
        const auto& M3 = M[3];
        for (size_t b = 0; b < M3.size(); ++b) {
            int c = static_cast<int>(rng() % 13);
            if (!c) continue;
            for (size_t a = 0; a < N.size(); ++a) if (N[a].c0) {
                Mon m = mon_mul(M3[a], M3[b]);
                int id = mon_index(m);
                F[id] = (F[id] + c * N[a].c0) % 13;
            }
        }
    }
    return F;
}

// Generic Schubert-cell generators: rows r_0..r_{k-1} of a k x n RREF matrix with pivots piv[],
// G(sum_r s_r row_r) for a form G (coefficients on monomials(deg) of n <= 6 variables, zero-padded to 6).
// Returns the coefficients of all monomials in (s_0..s_{k-1}) as polynomials in the free entries.
static std::vector<Poly9> cell_generators_general(const std::vector<int>& Gc, int deg, int n, const std::vector<int>& piv, int& nvars) {
    int k = static_cast<int>(piv.size());
    const auto& Md = mons()[deg];
    std::vector<bool> is_piv(n, false);
    for (int p : piv) is_piv[p] = true;
    std::vector<std::vector<int>> var_of(k, std::vector<int>(n, -1));
    int nv = 0;
    for (int r = k - 1; r >= 0; --r)
        for (int c = piv[r] + 1; c < n; ++c)
            if (!is_piv[c]) var_of[r][c] = nv++;
    nvars = nv;
    if (nv > 9) throw std::runtime_error("too many cell variables");
    using CoeffPoly = std::unordered_map<uint64_t, int>;
    using SP = std::map<int, CoeffPoly>;   // key: exponent vector of (s_0..s_{k-1}) encoded base 16
    auto mul = [](const SP& A, const SP& B) {
        SP R;
        for (const auto& [ka, ma] : A)
            for (const auto& [kb, mb] : B) {
                auto& dst = R[ka + kb];
                for (const auto& [pa, va] : ma) if (va % 13) {
                    int64_t da = static_cast<int64_t>(pa) - static_cast<int64_t>(ONE_KEY);
                    for (const auto& [pb, vb] : mb) if (vb % 13) {
                        uint64_t pr = static_cast<uint64_t>(static_cast<int64_t>(pb) + da);
                        dst[pr] = (dst[pr] + (va % 13) * (vb % 13)) % 13;
                    }
                }
            }
        return R;
    };
    std::vector<SP> col_lin(n);
    for (int col = 0; col < n; ++col)
        for (int r = 0; r < k; ++r) {
            int key = 1; for (int q = 0; q < r; ++q) key *= 16;
            if (piv[r] == col) col_lin[col][key][ONE_KEY] = 1;
            else if (var_of[r][col] >= 0) { M9 e{}; e[var_of[r][col]] = 1; col_lin[col][key][pack9(e)] = 1; }
        }
    std::vector<std::vector<SP>> pw(n, std::vector<SP>(deg + 1));
    for (int col = 0; col < n; ++col) {
        pw[col][0][0][ONE_KEY] = 1;
        for (int e = 1; e <= deg; ++e) pw[col][e] = mul(pw[col][e - 1], col_lin[col]);
    }
    std::map<int, CoeffPoly> acc;
    for (size_t mi = 0; mi < Md.size(); ++mi) {
        int fc = md(Gc[mi]);
        if (!fc) continue;
        const auto& m = Md[mi];
        bool okm = true;
        for (int c = n; c < 6; ++c) if (m[c]) okm = false;
        if (!okm) continue;
        SP term; bool first = true;
        for (int col = 0; col < n; ++col) if (m[col] > 0) {
            if (first) { term = pw[col][m[col]]; first = false; } else term = mul(term, pw[col][m[col]]);
        }
        if (first) { term[0][ONE_KEY] = 1; }
        for (const auto& [kk, mp] : term) { auto& dst = acc[kk]; for (const auto& [pm, v] : mp) if (v % 13) dst[pm] = (dst[pm] + fc * (v % 13)) % 13; }
    }
    std::vector<Poly9> gens;
    for (auto& [kk, mp] : acc) {
        Poly9 p;
        for (const auto& [pm, v] : mp) if (v % 13) p.t.push_back({pm, static_cast<uint8_t>(v % 13)});
        p.normalize();
        if (!p.t.empty()) gens.push_back(std::move(p));
    }
    return gens;
}

static std::string poly_to_singular(const Poly9& p, int nv) {
    std::ostringstream o;
    bool first = true;
    for (const auto& [k, c] : p.t) {
        M9 e = unpack9(k);
        if (!first) o << "+";
        first = false;
        o << static_cast<int>(c);
        for (int i = 0; i < nv; ++i) if (e[i]) { o << "*a(" << (i + 1) << ")"; if (e[i] > 1) o << "^" << static_cast<int>(e[i]); }
    }
    if (first) o << "0";
    return o.str();
}

int main(int argc, char** argv) {
    std::string witness, out, control = "none", mode = "section-lines", emit_dir;
    uint64_t scramble = 0, hseed = 7;
    int threads = default_threads();
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto nxt = [&]() { return std::string(argv[++i]); };
        if (a == "--witness") witness = nxt();
        else if (a == "--out") out = nxt();
        else if (a == "--scramble") scramble = std::stoull(nxt());
        else if (a == "--control") control = nxt();
        else if (a == "--threads") threads = std::stoi(nxt());
        else if (a == "--mode") mode = nxt();
        else if (a == "--hyperplane-seed") hseed = std::stoull(nxt());
        else if (a == "--emit-singular") emit_dir = nxt();
    }
    auto t0 = std::chrono::steady_clock::now();
    Sextic F{};
    std::string source;
    std::mt19937 rng(static_cast<uint32_t>(scramble * 2654435761ULL + 17));
    if (control == "plane13") { F = planted_plane_sextic(rng); source = "planted F_13-plane in the Schubert cell with pivots (1,2,3)"; }
    else if (control == "plane3") { std::array<std::array<FP3, 6>, 3> ell; F = planted_fp3_planes_sextic(rng, ell); source = "planted Galois orbit of three F_{13^3}-planes in the cell with pivots (1,2,3)"; }
    else {
        auto s = slurp(witness);
        auto v = json_int_array(s, "F_coeffs");
        if (v.size() != 462) throw std::runtime_error("F_coeffs must have 462 entries");
        for (int i = 0; i < 462; ++i) F[i] = md(static_cast<int>(v[i]));
        source = witness;
    }
    if (scramble) {
        std::mt19937 rg(static_cast<uint32_t>(scramble));
        F = substitute(F, random_gl6(rg));
    }
    // Cells and the form whose Fano scheme is tested.
    //   planes        : 2-planes in X = V(F) subset P^5, 20 cells of Gr(3,6), <= 9 variables, 28 equations.
    //   section-lines : lines in Y = X cap H subset H = P^4 for a random F_13-hyperplane H, 10 cells of
    //                   Gr(2,5), <= 6 variables, 7 equations. Every 2-plane of X meets H in a line (or lies
    //                   in H), so F_1(Y)(closure) = empty implies F_2(X)(closure) = empty.
    std::vector<int> Gc;
    int n = 6, kdim = 3, gdeg = 6;
    std::string hdesc = "none";
    if (mode == "planes") {
        Gc.assign(F.begin(), F.end());
    } else {
        // H = {x5 = h0 x0 + ... + h4 x4}: substitute x5 into F to get a sextic in x0..x4.
        // When the witness lists its quadric surfaces, H is chosen so that every S cap H is a smooth conic
        // (otherwise H would contain a ruling of S and the section would contain a line for that reason).
        std::vector<QuadSurf> geo;
        if (!witness.empty() && control == "none" && !scramble) {
            auto sw = slurp(witness);
            if (sw.find("\"orbits_V\"") != std::string::npos) {
                auto osz = json_int_array(sw, "orbit_sizes");
                auto ov = json_int_array(sw, "orbits_V");
                for (size_t o = 0; o < osz.size(); ++o) {
                    std::array<Vec6, 4> V{};
                    for (int r = 0; r < 4; ++r) for (int c = 0; c < 6; ++c) { size_t b = o * 72 + r * 18 + c * 3; V[r][c] = {static_cast<int>(ov[b]), static_cast<int>(ov[b + 1]), static_cast<int>(ov[b + 2])}; }
                    QuadSurf S = make_quadsurf(V, static_cast<int>(osz[o]));
                    for (int k = 0; k < S.orbit_size; ++k) geo.push_back(frob_surf(S, k));
                }
            }
        }
        std::array<std::array<int, 6>, 6> g{};
        int tries = 0;
        for (;; ++hseed, ++tries) {
            std::mt19937 hr(static_cast<uint32_t>(hseed * 7919 + 3));
            g = {};
            for (int i = 0; i < 5; ++i) g[i][i] = 1;
            for (int j = 0; j < 5; ++j) g[5][j] = static_cast<int>(hr() % 13);
            // linear form of H: x5 - sum h_j x_j
            Vec6 hl{};
            for (int j = 0; j < 5; ++j) hl[j] = FP3::k(-g[5][j]);
            hl[5] = {1, 0, 0};
            bool good = true;
            for (const auto& S : geo) {
                std::array<FP3, 4> hv{};
                for (int r = 0; r < 4; ++r) for (int k = 0; k < 6; ++k) hv[r] = add(hv[r], mul(hl[k], S.V[r][k]));
                int piv = -1;
                for (int r = 0; r < 4; ++r) if (!hv[r].is_zero()) { piv = r; break; }
                if (piv < 0) { good = false; break; }
                // basis of {z : hv . z = 0}
                std::vector<std::array<FP3, 4>> B;
                for (int r = 0; r < 4; ++r) if (r != piv) { std::array<FP3, 4> z{}; z[r] = {1, 0, 0}; z[piv] = neg(mul(hv[r], inv(hv[piv]))); B.push_back(z); }
                // Gram matrix of 2 * (z0 z3 - z1 z2) on the plane
                auto bil = [&](const std::array<FP3, 4>& u, const std::array<FP3, 4>& w) {
                    return sub(add(mul(u[0], w[3]), mul(u[3], w[0])), add(mul(u[1], w[2]), mul(u[2], w[1])));
                };
                FP3 Gm[3][3];
                for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) Gm[a][b] = bil(B[a], B[b]);
                FP3 det = sub(add(mul(Gm[0][0], sub(mul(Gm[1][1], Gm[2][2]), mul(Gm[1][2], Gm[2][1]))),
                                  mul(Gm[0][2], sub(mul(Gm[1][0], Gm[2][1]), mul(Gm[1][1], Gm[2][0])))),
                              mul(Gm[0][1], sub(mul(Gm[1][0], Gm[2][2]), mul(Gm[1][2], Gm[2][0]))));
                if (det.is_zero()) { good = false; break; }
            }
            if (good || tries > 200) break;
        }
        std::ostringstream hd;
        hd << "x5 = ";
        for (int j = 0; j < 5; ++j) hd << g[5][j] << "*x" << j << (j < 4 ? " + " : "");
        hd << " (seed " << hseed << ", " << geo.size() << " surfaces checked for smooth conic sections)";
        hdesc = hd.str();
        Sextic FY = substitute(F, g);
        Gc.assign(FY.begin(), FY.end());
        for (int i = 0; i < 462; ++i) if (mons()[6][i][5] && md(Gc[i])) throw std::runtime_error("x5 survived substitution");
        n = 5; kdim = 2;
    }
    struct Cell { std::vector<int> piv; int nv = 0; bool unit = false; F4Stats st; double secs = 0; int ngens = 0; };
    std::vector<Cell> cells;
    if (kdim == 3) { for (int p2 = n - 1; p2 >= 2; --p2) for (int p1 = p2 - 1; p1 >= 1; --p1) for (int p0 = p1 - 1; p0 >= 0; --p0) cells.push_back({{p0, p1, p2}}); }
    else { for (int p1 = n - 1; p1 >= 1; --p1) for (int p0 = p1 - 1; p0 >= 0; --p0) cells.push_back({{p0, p1}}); }
    std::atomic<size_t> next{0};
    std::vector<std::thread> pool;
    for (int t = 0; t < std::max(1, threads); ++t)
        pool.emplace_back([&]() {
            while (true) {
                size_t i = next.fetch_add(1);
                if (i >= cells.size()) break;
                auto tc = std::chrono::steady_clock::now();
                auto gens = cell_generators_general(Gc, gdeg, n, cells[i].piv, cells[i].nv);
                cells[i].ngens = static_cast<int>(gens.size());
                if (!emit_dir.empty()) {
                    std::ostringstream fn;
                    fn << emit_dir << "/cell";
                    for (int p : cells[i].piv) fn << "_" << p;
                    fn << ".sing";
                    std::ofstream sf(fn.str());
                    int nv = std::max(1, cells[i].nv);
                    sf << "ring r = 13, (a(1.." << nv << ")), dp;\noption(redSB);\nideal I =\n";
                    for (size_t g = 0; g < gens.size(); ++g) sf << "  " << poly_to_singular(gens[g], cells[i].nv) << (g + 1 < gens.size() ? ",\n" : ";\n");
                    if (gens.empty()) sf << "  0;\n";
                    sf << "ideal G = std(I);\nprint(\"UNIT=\" + string(dim(G) == -1));\nquit;\n";
                }
                cells[i].unit = f4_unit(std::move(gens), cells[i].st);
                cells[i].secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - tc).count();
                std::ostringstream lg;
                lg << "  [cell";
                for (int p : cells[i].piv) lg << " " << p;
                lg << "] nvars=" << cells[i].nv << " one_in_ideal=" << cells[i].unit << " max_deg=" << cells[i].st.max_deg << " max_cols=" << cells[i].st.max_cols << " (" << cells[i].secs << "s)\n";
                std::cout << lg.str();
            }
        });
    for (auto& th : pool) th.join();
    int n_unit = 0;
    size_t worst_cols = 0;
    int worst_deg = 0;
    for (const auto& c : cells) { n_unit += c.unit; worst_cols = std::max(worst_cols, c.st.max_cols); worst_deg = std::max(worst_deg, c.st.max_deg); }
    int ncells = static_cast<int>(cells.size());
    double tot = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::ostringstream js;
    js << "{\n  \"source\": \"" << source << "\",\n  \"mode\": \"" << mode << "\",\n  \"hyperplane\": \"" << hdesc << "\",\n  \"scramble_seed\": " << scramble << ",\n  \"cells\": [\n";
    for (size_t i = 0; i < cells.size(); ++i) {
        const auto& c = cells[i];
        js << "    {\"pivots\": [";
        for (size_t q = 0; q < c.piv.size(); ++q) js << c.piv[q] << (q + 1 < c.piv.size() ? "," : "");
        js << "], \"nvars\": " << c.nv << ", \"generators\": " << c.ngens << ", \"one_in_ideal\": " << (c.unit ? "true" : "false")
           << ", \"max_deg\": " << c.st.max_deg << ", \"max_cols\": " << c.st.max_cols << ", \"seconds\": " << c.secs << "}" << (i + 1 < cells.size() ? ",\n" : "\n");
    }
    js << "  ],\n  \"cell_count\": " << ncells << ",\n  \"cells_with_one_in_ideal\": " << n_unit << ",\n  \"plane_free_over_closure\": " << (n_unit == ncells ? "true" : "false")
       << ",\n  \"worst_deg\": " << worst_deg << ",\n  \"worst_cols\": " << worst_cols << ",\n  \"seconds\": " << tot << "\n}\n";
    if (!out.empty()) { std::ofstream f(out); f << js.str(); }
    std::cout << "{\"source\":\"" << source << "\",\"mode\":\"" << mode << "\",\"cells\":" << ncells << ",\"cells_with_one_in_ideal\":" << n_unit
              << ",\"plane_free_over_closure\":" << (n_unit == ncells ? "true" : "false") << ",\"seconds\":" << tot << "}\n";
    if (control == "none") return n_unit == ncells ? 0 : 2;
    return n_unit < ncells ? 0 : 3;   // controls must NOT certify plane-freeness
}

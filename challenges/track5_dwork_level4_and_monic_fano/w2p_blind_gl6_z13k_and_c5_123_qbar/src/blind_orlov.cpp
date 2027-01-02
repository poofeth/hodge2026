// blind_orlov.cpp
// Hypothesis H4.1: a strict blind 13-adic inverse Orlov solver.
//
// Phase "scramble" reads the Wave 2j lift of the asymmetric 426/426 plane-free sextic fourfold,
// rebuilds the Koszul data of every surface over Z / 13^K from scratch, picks a hidden unimodular
// g in GL_6(Z / 13^K) from a seed, and writes two files: the blind input, holding nothing but the 462
// coefficients of F' = F o g and the 6188 coefficients of the degree 12 class P', and the hidden
// truth, which the solver never reads.
//
// Phase "solve" reads the blind input alone and
//   1. recovers the fourteen surfaces modulo 13 from F' alone, by the line cascade of blind_recover.hpp,
//   2. lifts each surface independently inside {F'_k = 0} through its own 49 x 17 normal bundle
//      Hensel Jacobian, the cokernel of which has dimension 32 = -chi(N_{S/X}),
//   3. divides F'_k and builds the fourteen 8x8 Koszul operators with Q^2 = F'_k I_8,
//   4. computes the Grothendieck residue of each surface, checks the fourteen by fourteen matrix
//      phi_i(P_j) is symmetric with diagonal 200, and certifies rank(H_{P'}) = 426 over Z / 13^K by a
//      unit 426 x 426 minor with a vanishing complementary block,
//   5. recovers the weights exactly from the degree 12 identity, with zero residual.
//
// Usage: blind_orlov --phase scramble|solve --K 8|16 [options]
#include "blind_recover.hpp"
#include "jsonmin.hpp"
#include "surf.hpp"

#include <chrono>
#include <cstring>
#include <iostream>
#include <random>

using zp::Z;
using p6::Poly;
using p6::BiForm;

static std::chrono::steady_clock::time_point T0;
static double secs() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - T0).count(); }

static Z z_from_ull(unsigned long long v) {
    std::vector<unsigned long long> L;
    for (int i = 0; i < zp::g_nl; ++i) { L.push_back(v % zp::LB); v /= zp::LB; }
    return zp::from_limbs(L);
}
static std::string z_limbs_json(const Z& x) {
    std::ostringstream o;
    o << "[";
    for (int i = 0; i < zp::g_nl; ++i) { if (i) o << ","; o << x.a[i]; }
    o << "]";
    return o.str();
}

// ---- the 49 x 24 normal bundle Jacobian and the per surface Hensel lift ----------------------
struct LiftReport {
    int jac_rank_mod13 = -1;
    int kernel_mod13 = -1;
    int coker = -1;
    int steps = 0;
    int final_val = -1;
    bool ok = false;
};

static BiForm restrict49(const Poly& F, const Z V[4][6]) { return p6::restrict_to_surface(F, V); }

// Columns of the Jacobian: d(F|_S)/dV[r][c] = (dF/dx_c)|_S * z_r with z = (su, sv, tu, tv).
static void build_jac49(const Poly& F, const Z V[4][6], std::vector<std::vector<Z>>& J) {
    J.assign(49, std::vector<Z>(24));
    for (int c = 0; c < 6; ++c) {
        Poly dF = p6::pderiv(F, c);
        BiForm b = p6::restrict_to_surface(dF, V);      // bidegree (5,5)
        for (int i = 0; i <= 5; ++i) for (int j = 0; j <= 5; ++j) {
            const Z& val = b.at(i, j);
            if (zp::is_zero(val)) continue;
            int di[4] = {i, i, i + 1, i + 1};
            int dj[4] = {j, j + 1, j, j + 1};
            for (int r = 0; r < 4; ++r) J[di[r] * 7 + dj[r]][r * 6 + c] = zp::add(J[di[r] * 7 + dj[r]][r * 6 + c], val);
        }
    }
}

static LiftReport hensel_surface(const Poly& F, Z V[4][6]) {
    LiftReport R;
    std::vector<std::vector<Z>> J;
    build_jac49(F, V, J);
    std::vector<std::vector<int>> J13(49, std::vector<int>(24));
    for (int i = 0; i < 49; ++i) for (int j = 0; j < 24; ++j) J13[i][j] = zp::mod13(J[i][j]);
    R.jac_rank_mod13 = zp::rank13(J13, 24);
    R.kernel_mod13 = 24 - R.jac_rank_mod13;
    R.coker = 49 - R.jac_rank_mod13;
    if (R.jac_rank_mod13 != 17) return R;
    // A unit 17 x 17 minor: the pivot columns fix the gauge slice (the 7 frozen coordinates are the
    // Segre reparametrisation directions) and the pivot rows give the left inverse used by Newton.
    std::vector<int> pivcols, pivrows;
    {
        std::vector<std::vector<int>> A = J13;
        std::vector<int> rowid(49);
        for (int i = 0; i < 49; ++i) rowid[i] = i;
        int nr = 49, r = 0;
        for (int c = 0; c < 24 && r < nr; ++c) {
            int p = -1;
            for (int i = r; i < nr; ++i) if (f13::md(A[i][c])) { p = i; break; }
            if (p < 0) continue;
            std::swap(A[r], A[p]);
            std::swap(rowid[r], rowid[p]);
            int iv = f13::INV[f13::md(A[r][c])];
            for (int j = 0; j < 24; ++j) A[r][j] = f13::md(A[r][j] * iv);
            for (int i = 0; i < nr; ++i) if (i != r && f13::md(A[i][c])) {
                int f = f13::md(A[i][c]);
                for (int j = 0; j < 24; ++j) A[i][j] = f13::md(A[i][j] - f * A[r][j]);
            }
            pivcols.push_back(c);
            pivrows.push_back(rowid[r]);
            ++r;
        }
    }
    // Newton on the square 17 x 17 system; the other 32 equations are checked, not solved, and they
    // come along because the true solution exists. Convergence is quadratic in the 13-adic valuation.
    for (int it = 0; it < zp::g_K + 6; ++it) {
        BiForm res = restrict49(F, V);
        bool zero = true;
        int mv = zp::g_K;
        for (int k = 0; k < 49; ++k) { if (!zp::is_zero(res.c[k])) zero = false; mv = std::min(mv, zp::val13(res.c[k])); }
        R.final_val = zero ? zp::g_K : mv;
        if (zero) { R.ok = true; R.steps = it; return R; }
        build_jac49(F, V, J);
        std::vector<std::vector<Z>> A(17, std::vector<Z>(17));
        std::vector<Z> b(17);
        for (int i = 0; i < 17; ++i) {
            for (int j = 0; j < 17; ++j) A[i][j] = J[pivrows[i]][pivcols[j]];
            b[i] = zp::neg(res.c[pivrows[i]]);
        }
        std::vector<Z> dx;
        if (!zp::solve_full_col_rank(A, b, 17, dx, false)) return R;
        for (int j = 0; j < 17; ++j) {
            int r = pivcols[j] / 6, c = pivcols[j] % 6;
            V[r][c] = zp::add(V[r][c], dx[j]);
        }
        R.steps = it + 1;
    }
    BiForm res = restrict49(F, V);
    bool zero = true;
    for (int k = 0; k < 49; ++k) if (!zp::is_zero(res.c[k])) zero = false;
    R.ok = zero;
    if (zero) R.final_val = zp::g_K;
    return R;
}

// ---- helpers ---------------------------------------------------------------------------------
struct SurfPack {
    sf::Surface S;
    sf::Koszul K;
    Poly P;                      // det Jac, degree 12
    sf::Residue res;
    std::vector<Z> phi;          // phi_S on the 6188 monomials of degree 12
    int shift_tag = 0;           // 0 when the canonical division is already a regular sequence
    bool koszul8 = false;
};

// Failure codes: 1 presentation, 2 division, 3 class vanishes, 4 residue.
static int build_pack(const Poly& F, const Z V[4][6], SurfPack& out, bool want_phi, bool want_mf) {
    out.S = sf::make_surface(V);
    if (!out.S.ok) return 1;
    out.K = sf::koszul_divide(out.S, F);
    if (!out.K.ok) return 2;
    if (want_mf) out.koszul8 = sf::koszul_check(out.K, F);
    out.P = sf::class_detjac(out.K);
    if (out.P.is_zero()) return 3;
    if (want_phi) {
        out.res = sf::residue_functional(out.S, out.K, out.P);
        for (int tag = 1; tag <= 24 && !out.res.ok; ++tag) {
            sf::Koszul Ks = sf::syzygy_shift(out.K, tag);
            if (!sf::koszul_identity_holds(Ks, F)) continue;
            out.res = sf::residue_functional(out.S, Ks, out.P);
            if (out.res.ok) out.shift_tag = tag;
        }
        if (!out.res.ok) return 4;
        out.phi = sf::phi_on_degree12(out.S, out.res);
    }
    return 0;
}

int main(int argc, char** argv) {
    T0 = std::chrono::steady_clock::now();
    std::string phase = "solve", witness, lift, blind_in = "data/blind_input.json", truth = "data/hidden_truth.json", outj;
    int K = 8;
    unsigned seed = 20270101u;
    int fault = 0;            // 0 none, 1 perturb F', 2 singular g, 3 plant a fake surface, 4 zero weights
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto nx = [&]() { return std::string(argv[++i]); };
        if (a == "--phase") phase = nx();
        else if (a == "--K") K = std::stoi(nx());
        else if (a == "--witness") witness = nx();
        else if (a == "--lift") lift = nx();
        else if (a == "--blind") blind_in = nx();
        else if (a == "--truth") truth = nx();
        else if (a == "--out") outj = nx();
        else if (a == "--seed") seed = static_cast<unsigned>(std::stoul(nx()));
        else if (a == "--fault") fault = std::stoi(nx());
        else { std::cerr << "unknown option " << a << "\n"; return 2; }
    }
    zp::set_K(K);
    std::ostringstream js;
    js << "{\n  \"phase\": \"" << phase << "\", \"K\": " << K << ", \"modulus\": \"13^" << K << "\", \"seed\": " << seed << ", \"fault\": " << fault << ",\n";

    if (phase == "scramble") {
        std::string ws = jm::slurp(witness), ls = jm::slurp(lift);
        auto Fl = jm::get_uints(ls, "F_coeffs");
        auto Vl = jm::get_uints(ls, "surfaces_V");
        auto rw = jm::get_uints(ws, "residue_weights");
        if (Fl.size() != 462 || Vl.size() != 14 * 24 || rw.size() != 14) { std::cerr << "unexpected input shapes\n"; return 2; }
        Poly F(6);
        for (int i = 0; i < 462; ++i) F.c[i] = z_from_ull(Fl[i]);
        std::vector<std::array<std::array<Z, 6>, 4>> V(14);
        for (int o = 0; o < 14; ++o) for (int r = 0; r < 4; ++r) for (int c = 0; c < 6; ++c) V[o][r][c] = z_from_ull(Vl[(o * 4 + r) * 6 + c]);
        // sanity: the lift really does carry the surfaces
        int lift_ok = 0;
        for (int o = 0; o < 14; ++o) {
            Z VV[4][6];
            for (int r = 0; r < 4; ++r) for (int c = 0; c < 6; ++c) VV[r][c] = V[o][r][c];
            BiForm b = p6::restrict_to_surface(F, VV);
            if (b.is_zero()) ++lift_ok;
        }
        js << "  \"input_lift_surfaces_on_X\": " << lift_ok << ",\n";
        // hidden unimodular g
        std::mt19937 rng(seed);
        Z g[6][6], gi[6][6];
        while (true) {
            std::vector<std::vector<Z>> M(6, std::vector<Z>(12));
            for (int r = 0; r < 6; ++r) for (int c = 0; c < 6; ++c) { g[r][c] = z_from_ull(rng() % (fault == 2 ? 13ULL : zp::LB)); M[r][c] = g[r][c]; }
            if (fault == 2) { for (int c = 0; c < 6; ++c) g[0][c] = zp::mul(g[0][c], zp::from_i64(13)); for (int c = 0; c < 6; ++c) M[0][c] = g[0][c]; }
            for (int r = 0; r < 6; ++r) M[r][6 + r] = zp::from_i64(1);
            std::vector<int> pv;
            sf::rref_rows(M, 12, pv);
            bool full = (pv.size() == 6);
            for (int i = 0; i < 6 && full; ++i) if (pv[i] != i) full = false;
            if (!full) { if (fault == 2) { js << "  \"singular_g_rejected\": true,\n"; break; } continue; }
            for (int r = 0; r < 6; ++r) for (int c = 0; c < 6; ++c) gi[r][c] = M[r][6 + c];
            break;
        }
        Poly Fp = p6::compose_linear(F, g);
        // scrambled surfaces: V'[r][d] = sum_e gi[d][e] V[r][e]
        std::vector<std::array<std::array<Z, 6>, 4>> Vp(14);
        for (int o = 0; o < 14; ++o) for (int r = 0; r < 4; ++r) for (int d = 0; d < 6; ++d) {
            Z s;
            for (int e = 0; e < 6; ++e) s = zp::add(s, zp::mul(gi[d][e], V[o][r][e]));
            Vp[o][r][d] = s;
        }
        int on_ok = 0;
        std::vector<SurfPack> packs(14);
        for (int o = 0; o < 14; ++o) {
            Z VV[4][6];
            for (int r = 0; r < 4; ++r) for (int c = 0; c < 6; ++c) VV[r][c] = Vp[o][r][c];
            BiForm b = p6::restrict_to_surface(Fp, VV);
            if (b.is_zero()) ++on_ok;
            int code = build_pack(Fp, VV, packs[o], true, false);
            if (code != 0) {
                js << "  \"scramble_refused\": true, \"failed_surface\": " << o << ", \"pack_code\": " << code
                   << ",\n  \"note\": \"a non-unimodular scrambling matrix destroys the 3-plane presentation\",\n"
                   << "  \"seconds\": " << secs() << ",\n  \"all_checks_pass\": false\n}\n";
                std::cout << js.str();
                if (!outj.empty()) { std::ofstream f(outj); f << js.str(); }
                return 0;
            }
        }
        js << "  \"scrambled_surfaces_on_Xp\": " << on_ok << ",\n";
        // Pick the hidden weight vector. Candidate 0 is the witness residue weight vector; later
        // candidates are deterministic. A vector is accepted when the Hankel matrix of the resulting
        // functional has rank exactly 426 = dim R(F)_6 modulo 13, that is when Ann(P)_6 vanishes.
        std::vector<int> wsel(14, 0);
        int attempt = -1, sel_rank = -1;
        {
            std::mt19937 wr(seed ^ 0x5bf03635u);
            const auto& M6d = p6::mons()[6];
            for (int at = 0; at < 64; ++at) {
                std::vector<int> cand(14);
                if (at == 0) { for (int o = 0; o < 14; ++o) cand[o] = static_cast<int>(rw[o] % 13); }
                else { for (int o = 0; o < 14; ++o) cand[o] = 1 + static_cast<int>(wr() % 12); }
                if (fault == 4) { for (int o = 0; o < 14; ++o) cand[o] = 0; }
                std::vector<int> lam13(p6::nm(12), 0);
                for (int o = 0; o < 14; ++o) if (cand[o]) for (int k = 0; k < p6::nm(12); ++k)
                    lam13[k] = f13::md(lam13[k] + cand[o] * zp::mod13(packs[o].phi[k]));
                std::vector<std::vector<int>> H(462, std::vector<int>(462));
                for (int a2 = 0; a2 < 462; ++a2) for (int b2 = a2; b2 < 462; ++b2) {
                    int id = p6::mon_index(p6::mon_mul(M6d[a2], M6d[b2]));
                    H[a2][b2] = H[b2][a2] = lam13[id];
                }
                int rk = f13::rank_of(H, 462);
                if (at == 0) sel_rank = rk;
                if (rk == 426 || fault == 4) { wsel = cand; attempt = at; sel_rank = rk; break; }
            }
        }
        js << "  \"weight_attempt\": " << attempt << ", \"weight_hankel_rank_mod13\": " << sel_rank << ",\n";
        if (attempt < 0) { std::cerr << "scramble: no weight vector of full Hankel rank found\n"; return 3; }
        Poly Pp(12);
        for (int o = 0; o < 14; ++o) {
            Z w = zp::from_i64(wsel[o]);
            for (int i = 0; i < p6::nm(12); ++i) Pp.c[i] = zp::add(Pp.c[i], zp::mul(w, packs[o].P.c[i]));
        }
        if (fault == 1) Fp.c[7] = zp::add(Fp.c[7], zp::pow13(K - 1));
        // write the blind input
        {
            std::ostringstream o;
            o << "{\n \"K\": " << K << ",\n \"note\": \"blind input: only F' and P'\",\n \"F\": [";
            for (int i = 0; i < 462; ++i) { if (i) o << ","; o << z_limbs_json(Fp.c[i]); }
            o << "],\n \"P\": [";
            for (int i = 0; i < p6::nm(12); ++i) { if (i) o << ","; o << z_limbs_json(Pp.c[i]); }
            o << "]\n}\n";
            std::ofstream f(blind_in);
            f << o.str();
        }
        {
            std::ostringstream o;
            o << "{\n \"K\": " << K << ",\n \"weights\": [";
            for (int i = 0; i < 14; ++i) { if (i) o << ","; o << wsel[i]; }
            o << "],\n \"g\": [";
            for (int r = 0; r < 6; ++r) for (int c = 0; c < 6; ++c) { if (r || c) o << ","; o << z_limbs_json(g[r][c]); }
            o << "],\n \"surface_keys\": [";
            for (int oi = 0; oi < 14; ++oi) {
                int V13[4][6];
                for (int r = 0; r < 4; ++r) for (int c = 0; c < 6; ++c) V13[r][c] = zp::mod13(Vp[oi][r][c]);
                if (oi) o << ",";
                o << "\"" << br::surface_key(V13) << "\"";
            }
            o << "]\n}\n";
            std::ofstream f(truth);
            f << o.str();
        }
        js << "  \"wrote_blind_input\": \"" << blind_in << "\", \"wrote_truth\": \"" << truth << "\",\n";
        js << "  \"seconds\": " << secs() << ",\n  \"all_checks_pass\": " << ((lift_ok == 14 && on_ok == 14) ? "true" : "false") << "\n}\n";
        std::cout << js.str();
        if (!outj.empty()) { std::ofstream f(outj); f << js.str(); }
        return 0;
    }

    // ---------------------------------------------------------------------------------------
    // phase solve: the only input is the blind file.
    // ---------------------------------------------------------------------------------------
    std::string bs = jm::slurp(blind_in);
    auto Fl = jm::get_uints(bs, "F");
    auto Pl = jm::get_uints(bs, "P");
    int NL = zp::g_nl;
    if (static_cast<int>(Fl.size()) != 462 * NL || static_cast<int>(Pl.size()) != p6::nm(12) * NL) {
        std::cerr << "blind input shape mismatch: " << Fl.size() << " " << Pl.size() << "\n"; return 2;
    }
    Poly F(6), Ptarget(12);
    for (int i = 0; i < 462; ++i) { std::vector<unsigned long long> L(Fl.begin() + i * NL, Fl.begin() + (i + 1) * NL); F.c[i] = zp::from_limbs(L); }
    for (int i = 0; i < p6::nm(12); ++i) { std::vector<unsigned long long> L(Pl.begin() + i * NL, Pl.begin() + (i + 1) * NL); Ptarget.c[i] = zp::from_limbs(L); }

    // step 1: blind recovery modulo 13
    std::vector<int> F13(462);
    for (int i = 0; i < 462; ++i) F13[i] = zp::mod13(F.c[i]);
    std::array<std::array<int, 6>, 5> hb{};
    for (int k = 0; k < 5; ++k) hb[k][k] = 1;               // the hyperplane x_5 = 0
    br::RecoveryStats st;
    auto Vrec = br::recover_surfaces(F13.data(), hb, st);
    double t_recover = secs();
    js << "  \"recover\": {\"hyperplane\": \"x5=0\", \"points_on_X_in_H\": " << st.hyperplane_points
       << ", \"direction_nodes\": " << st.direction_nodes << ", \"lines\": " << st.lines
       << ", \"disjoint_pairs\": " << st.disjoint_pairs << ", \"planes\": " << st.planes_with_three
       << ", \"triples_tested\": " << st.candidates << ", \"surfaces\": " << static_cast<int>(Vrec.size())
       << ", \"seconds\": " << t_recover << "},\n";
    {
        std::ostringstream o;
        for (size_t o2 = 0; o2 < Vrec.size(); ++o2) {
            int V13[4][6];
            for (int r = 0; r < 4; ++r) for (int c = 0; c < 6; ++c) V13[r][c] = Vrec[o2][r][c];
            if (o2) o << ",";
            o << "\"" << br::surface_key(V13) << "\"";
        }
        js << "  \"recovered_surface_keys\": [" << o.str() << "],\n";
    }
    if (fault == 3) {
        // planted fault: replace one recovered surface by a nearby non-surface
        if (!Vrec.empty()) Vrec[0][0][0] = f13::md(Vrec[0][0][0] + 1);
    }
    std::cout << "[recover] lines=" << st.lines << " surfaces=" << Vrec.size() << " (" << t_recover << "s)\n";

    // step 2: independent Hensel lift of each surface inside {F = 0}
    std::vector<SurfPack> packs;
    std::vector<LiftReport> lifts;
    int lifted = 0, mf_ok = 0;
    js << "  \"lifts\": [";
    for (size_t o = 0; o < Vrec.size(); ++o) {
        Z V[4][6];
        for (int r = 0; r < 4; ++r) for (int c = 0; c < 6; ++c) V[r][c] = zp::from_i64(Vrec[o][r][c]);
        LiftReport L = hensel_surface(F, V);
        lifts.push_back(L);
        if (o) js << ",";
        js << "{\"jac_rank\": " << L.jac_rank_mod13 << ", \"kernel\": " << L.kernel_mod13 << ", \"coker\": " << L.coker
           << ", \"steps\": " << L.steps << ", \"residual_val\": " << L.final_val << ", \"ok\": " << (L.ok ? "true" : "false");
        SurfPack pk;
        int code = 1;
        if (L.ok) { code = build_pack(F, V, pk, true, true); if (code == 0) { ++lifted; if (pk.koszul8) ++mf_ok; } }
        js << ", \"pack_code\": " << code << ", \"res_rank\": " << pk.res.rank << ", \"res_reason\": " << pk.res.reason << ", \"syzygy_shift\": " << pk.shift_tag << ", \"bad_rows\": " << pk.res.bad_rows << ", \"bad_val\": " << pk.res.bad_val
           << ", \"mf8\": " << ((code == 0 && pk.koszul8) ? "true" : "false") << "}";
        if (code == 0) packs.push_back(pk);
    }
    js << "],\n";
    double t_lift = secs();
    std::cout << "[lift] lifted=" << lifted << " mf8=" << mf_ok << " (" << t_lift << "s)\n";

    int n = static_cast<int>(packs.size());
    // step 3: residue consistency, phi_i(P_j) symmetric with diagonal 200
    bool sym = (n > 0);
    bool diag200 = (n > 0);
    std::vector<std::vector<Z>> Mij(n, std::vector<Z>(n));
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
        Z s;
        for (int k = 0; k < p6::nm(12); ++k) if (!zp::is_zero(packs[j].P.c[k])) s = zp::add(s, zp::mul(packs[i].phi[k], packs[j].P.c[k]));
        Mij[i][j] = s;
    }
    for (int i = 0; i < n; ++i) {
        if (!zp::eq(Mij[i][i], zp::from_i64(200))) diag200 = false;
        for (int j = 0; j < n; ++j) if (!zp::eq(Mij[i][j], Mij[j][i])) sym = false;
    }
    // every phi_i must annihilate J(F)_12 on its own
    int phi_kills_J = 0;
    for (int i = 0; i < n; ++i) {
        bool all = true;
        for (int c = 0; c < 6 && all; ++c) {
            Poly dF = p6::pderiv(F, c);
            const auto& M7 = p6::mons()[7];
            for (size_t t = 0; t < M7.size() && all; ++t) {
                Poly mm(7); mm.c[t] = zp::from_i64(1);
                Poly pr = p6::pmul(dF, mm);
                Z s;
                for (int k = 0; k < p6::nm(12); ++k) if (!zp::is_zero(pr.c[k])) s = zp::add(s, zp::mul(pr.c[k], packs[i].phi[k]));
                if (!zp::is_zero(s)) all = false;
            }
        }
        if (all) ++phi_kills_J;
    }
    // Each residue functional on its own must have Hankel rank 32 = dim (S / (L1, L2, q, Q1, Q2, G4))_6,
    // which is the Hilbert function of the six-form complete intersection in degree 6.
    int hank32 = 0;
    {
        const auto& M6d = p6::mons()[6];
        for (int i = 0; i < n; ++i) {
            std::vector<std::vector<int>> H(462, std::vector<int>(462));
            for (int a = 0; a < 462; ++a) for (int b2 = a; b2 < 462; ++b2) {
                int id = p6::mon_index(p6::mon_mul(M6d[a], M6d[b2]));
                H[a][b2] = H[b2][a] = zp::mod13(packs[i].phi[id]);
            }
            if (f13::rank_of(H, 462) == 32) ++hank32;
        }
    }
    js << "  \"residues\": {\"count\": " << n << ", \"per_surface_hankel_rank_32\": " << hank32 << ", \"symmetric\": " << (sym ? "true" : "false")
       << ", \"diagonal_200\": " << (diag200 ? "true" : "false") << ", \"phi_annihilates_J12\": " << phi_kills_J
       << ", \"generators_per_surface\": " << 6 * static_cast<int>(p6::mons()[7].size()) << "},\n";
    std::cout << "[residue] hank32=" << hank32 << "/" << n << " sym=" << sym << " diag200=" << diag200 << " killsJ=" << phi_kills_J << "/" << n << " (" << secs() << "s)\n";

    // step 4: recover the weights exactly from the degree 12 identity
    std::vector<Z> wrec(n);
    bool wok = false;
    int wresid = -1;
    if (n > 0) {
        std::vector<std::vector<Z>> A(p6::nm(12), std::vector<Z>(n));
        std::vector<Z> b(p6::nm(12));
        for (int k = 0; k < p6::nm(12); ++k) { for (int i = 0; i < n; ++i) A[k][i] = packs[i].P.c[k]; b[k] = Ptarget.c[k]; }
        wok = zp::solve_full_col_rank(A, b, n, wrec, true);
        if (wok) {
            Poly chk(12);
            for (int i = 0; i < n; ++i) for (int k = 0; k < p6::nm(12); ++k) chk.c[k] = zp::add(chk.c[k], zp::mul(wrec[i], packs[i].P.c[k]));
            p6::psub(chk, Ptarget);
            wresid = 0;
            for (int k = 0; k < p6::nm(12); ++k) if (!zp::is_zero(chk.c[k])) ++wresid;
        }
    }
    js << "  \"weights\": {\"solved\": " << (wok ? "true" : "false") << ", \"degree12_residual_terms\": " << wresid << ", \"values\": [";
    for (int i = 0; i < n; ++i) { if (i) js << ","; js << z_limbs_json(wrec[i]); }
    js << "], \"values_mod13\": [";
    for (int i = 0; i < n; ++i) { if (i) js << ","; js << zp::mod13(wrec[i]); }
    js << "]},\n";
    std::cout << "[weights] solved=" << wok << " residual_terms=" << wresid << " (" << secs() << "s)\n";

    // step 5: rank(H_P) = 426 over Z / 13^K by a unit minor
    int hrank = -1, hzero_block = -1;
    bool lam_kills_J = false;
    int lam_nonzero = 0;
    if (wok && n > 0) {
        std::vector<Z> lam(p6::nm(12));
        for (int i = 0; i < n; ++i) for (int k = 0; k < p6::nm(12); ++k) lam[k] = zp::add(lam[k], zp::mul(wrec[i], packs[i].phi[k]));
        for (int k = 0; k < p6::nm(12); ++k) if (!zp::is_zero(lam[k])) ++lam_nonzero;
        lam_kills_J = true;
        for (int c = 0; c < 6 && lam_kills_J; ++c) {
            Poly dF = p6::pderiv(F, c);
            const auto& M7 = p6::mons()[7];
            for (size_t t = 0; t < M7.size() && lam_kills_J; ++t) {
                Poly mm(7); mm.c[t] = zp::from_i64(1);
                Poly pr = p6::pmul(dF, mm);
                Z s;
                for (int k = 0; k < p6::nm(12); ++k) if (!zp::is_zero(pr.c[k])) s = zp::add(s, zp::mul(pr.c[k], lam[k]));
                if (!zp::is_zero(s)) lam_kills_J = false;
            }
        }
        const auto& M6d = p6::mons()[6];
        std::vector<std::vector<Z>> H(462, std::vector<Z>(462));
        for (int a = 0; a < 462; ++a) for (int b2 = a; b2 < 462; ++b2) {
            int id = p6::mon_index(p6::mon_mul(M6d[a], M6d[b2]));
            H[a][b2] = lam[id];
            H[b2][a] = lam[id];
        }
        std::vector<std::vector<Z>> HH = H;
        zp::Echelon E = zp::rref(HH, 462);
        hrank = E.rank;
        hzero_block = 0;
        for (int i = E.rank; i < 462; ++i) for (int j = 0; j < 462; ++j) if (!zp::is_zero(HH[i][j])) ++hzero_block;
    }
    js << "  \"hankel\": {\"size\": 462, \"unit_rank\": " << hrank << ", \"target\": 426, \"residual_entries_below_rank\": " << hzero_block
       << ", \"lambda_nonzero_terms\": " << lam_nonzero << ", \"lambda_annihilates_J12\": " << (lam_kills_J ? "true" : "false") << "},\n";
    std::cout << "[hankel] unit_rank=" << hrank << " tail=" << hzero_block << " lamJ=" << lam_kills_J << " (" << secs() << "s)\n";

    bool pass = (static_cast<int>(Vrec.size()) == 14) && (lifted == 14) && (mf_ok == 14) && sym && diag200 &&
                (phi_kills_J == 14) && (hank32 == 14) && wok && (wresid == 0) && (hrank == 426) && (hzero_block == 0) && lam_kills_J;
    js << "  \"seconds\": " << secs() << ",\n  \"all_checks_pass\": " << (pass ? "true" : "false") << "\n}\n";
    std::cout << js.str();
    if (!outj.empty()) { std::ofstream f(outj); f << js.str(); }
    return 0;
}

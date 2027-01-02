// verify426.cpp
// Independent verifier for a witness produced by build426 (F in S_6(F_13) plus (1,1,2) quadric-surface
// orbits over F_13 and F_{13^3}). It never trusts the builder's numbers; everything is recomputed:
//   surfaces: rank, Galois orbit structure, pairwise distinct, S subset V(F) on a 7x7 grid (bidegree 6)
//   h_Z (conditions on sextics), dim (I_Z)_6, nb_rk (joint normal-bundle obstruction rank), e_proj
//   smoothness R(F)_25 = 0, catalecticant ranks, dim of the infinitesimal automorphism algebra
//   per orbit: exact division F = L1 Q1 + L2 Q2 + q G4, 4x4 Koszul MF AB = BA = F I_4 over F_{13^3}[x],
//     12x12 Weil restriction AB = BA = F I_12 over F_13[x] (size-3 orbits), planted MF corruption caught
//   Kapustin-Li class: P_S = det d(L1,L2,q,Q1,Q2,G4)/dx; STr((dQ)^6) / P_S constant at random points
//   residue identity: soc_R(P_S h) = kappa_S * phi_S(h) for all h in S_12, phi_S the residue functional
//     of S/(L1,L2,q,Q1,Q2,G4) computed on a 13x13 grid of P^1 x P^1 (so Ann(P_S) = (L1,...,G4))
//   P_target = sum_m w_m Tr(P_m); rank of multiplication R_d -> R_{12+d} for d = 0..6 and, independently,
//     the rank of the 462x462 Hankel matrix lambda(m_a m_b) with lambda = soc_R(P_target * .)
//   writes blind inputs: plain, GL_6(F_13)-scrambled (P^g(y) = det(g) P(gy)), planted zero weights,
//     planted non-algebraic perturbation, plus the expected surfaces in scrambled coordinates.
// Usage: verify426 --witness W.json --outdir DIR [--threads N] [--scramble-seed S]
#include "ff13.hpp"
#include "jacring.hpp"
#include "kl426.hpp"
#include "quadsurf.hpp"

#include <chrono>
#include <iostream>
#include <random>

using namespace h41;

using Mat6 = std::array<std::array<int, 6>, 6>;

static std::vector<int> substitute_deg(const std::vector<int>& coeffs, int d, const Mat6& g) {
    const auto& M = mons();
    std::vector<int> R(M[d].size(), 0);
    for (size_t t = 0; t < M[d].size(); ++t) {
        int c = md(coeffs[t]);
        if (!c) continue;
        std::vector<int> cur = {1};
        int cd = 0;
        for (int i = 0; i < 6; ++i)
            for (int e = 0; e < M[d][t][i]; ++e) {
                std::vector<int> nxt(M[cd + 1].size(), 0);
                for (size_t a = 0; a < cur.size(); ++a) if (cur[a])
                    for (int j = 0; j < 6; ++j) if (g[i][j]) {
                        Mon m = M[cd][a]; m[j] += 1;
                        int id = mon_index(m);
                        nxt[id] = (nxt[id] + cur[a] * g[i][j]) % 13;
                    }
                cur = std::move(nxt);
                ++cd;
            }
        for (size_t i = 0; i < R.size(); ++i) if (cur[i]) R[i] = (R[i] + c * cur[i]) % 13;
    }
    return R;
}
static int det13(Mat6 A) {
    int det = 1;
    for (int c = 0; c < 6; ++c) {
        int piv = -1;
        for (int r = c; r < 6; ++r) if (md(A[r][c])) { piv = r; break; }
        if (piv < 0) return 0;
        if (piv != c) { std::swap(A[piv], A[c]); det = md(-det); }
        det = md(det * A[c][c]);
        int iv = INV13[md(A[c][c])];
        for (int r = c + 1; r < 6; ++r) {
            int f = md(A[r][c] * iv);
            for (int j = c; j < 6; ++j) A[r][j] = md(A[r][j] - f * A[c][j]);
        }
    }
    return det;
}
static Mat6 inverse13(const Mat6& A) {
    std::array<std::array<int, 12>, 6> aug{};
    for (int i = 0; i < 6; ++i) { for (int j = 0; j < 6; ++j) aug[i][j] = md(A[i][j]); aug[i][6 + i] = 1; }
    for (int c = 0; c < 6; ++c) {
        int piv = -1;
        for (int r = c; r < 6; ++r) if (aug[r][c]) { piv = r; break; }
        std::swap(aug[c], aug[piv]);
        int iv = INV13[aug[c][c]];
        for (int j = 0; j < 12; ++j) aug[c][j] = md(aug[c][j] * iv);
        for (int r = 0; r < 6; ++r) if (r != c && aug[r][c]) { int f = aug[r][c]; for (int j = 0; j < 12; ++j) aug[r][j] = md(aug[r][j] - f * aug[c][j]); }
    }
    Mat6 B{};
    for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) B[i][j] = aug[i][6 + j];
    return B;
}
static Mat6 random_dense_gl6(std::mt19937& rng) {
    while (true) {
        Mat6 g{};
        for (auto& r : g) for (auto& x : r) x = 1 + static_cast<int>(rng() % 12);
        if (det13(g)) return g;
    }
}

// lambda_v(h) = soc_R(v * h) for all monomials h of degree 12, v in R_12.
static std::vector<int> socle_functional(const JacobianRing& JR, const std::vector<uint8_t>& v) {
    const auto& M = mons();
    std::vector<std::vector<uint8_t>> cur = {v};   // indexed by monomials(s)
    for (int s = 0; s < 12; ++s) {
        const auto& Mn = M[s + 1];
        std::vector<std::vector<uint8_t>> nxt(Mn.size());
        for (size_t idx = 0; idx < Mn.size(); ++idx) {
            const Mon& m = Mn[idx];
            int j = 5; while (m[j] == 0) --j;
            Mon par = m; par[j] -= 1;
            nxt[idx] = JR.times_var(cur[mon_index(par)], 12 + s, j);
        }
        cur = std::move(nxt);
    }
    std::vector<int> out(M[12].size());
    for (size_t i = 0; i < out.size(); ++i) out[i] = cur[i][0];
    return out;
}

static std::string write_terms(const std::vector<int>& coeffs, int d) {
    std::ostringstream o;
    const auto& Md = mons()[d];
    int n = 0;
    for (int c : coeffs) if (md(c)) ++n;
    o << n << "\n";
    for (size_t i = 0; i < Md.size(); ++i) if (md(coeffs[i])) {
        for (int k = 0; k < 6; ++k) o << Md[i][k] << " ";
        o << md(coeffs[i]) << "\n";
    }
    return o.str();
}

static std::string key_string(const SurfKey& K) {
    std::ostringstream o;
    for (const auto& row : K.L) for (const auto& x : row) o << x.id() << ".";
    o << "|";
    for (const auto& x : K.q) o << x.id() << ".";
    return o.str();
}

int main(int argc, char** argv) {
    std::cout << std::unitbuf;
    std::string witness, outdir = ".";
    uint64_t scramble_seed = 20270101;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto nxt = [&]() { return std::string(argv[++i]); };
        if (a == "--witness") witness = nxt();
        else if (a == "--outdir") outdir = nxt();
        else if (a == "--scramble-seed") scramble_seed = std::stoull(nxt());
    }
    auto t0 = std::chrono::steady_clock::now();
    auto secs = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };
    std::string s = slurp(witness);
    auto fv = json_int_array(s, "F_coeffs");
    auto osz = json_int_array(s, "orbit_sizes");
    auto ov = json_int_array(s, "orbits_V");
    if (fv.size() != 462 || ov.size() != osz.size() * 72) throw std::runtime_error("malformed witness");
    Sextic F{};
    for (int i = 0; i < 462; ++i) F[i] = md(static_cast<int>(fv[i]));
    std::vector<QuadSurf> orbs;
    for (size_t o = 0; o < osz.size(); ++o) {
        std::array<Vec6, 4> V{};
        for (int r = 0; r < 4; ++r) for (int c = 0; c < 6; ++c) {
            size_t b = o * 72 + r * 18 + c * 3;
            V[r][c] = {static_cast<int>(ov[b]), static_cast<int>(ov[b + 1]), static_cast<int>(ov[b + 2])};
        }
        orbs.push_back(make_quadsurf(V, static_cast<int>(osz[o])));
    }
    bool ok = true;
    std::ostringstream js;
    js << "{\n  \"witness\": \"" << witness << "\",\n";
    // --- surfaces -------------------------------------------------------------------------------
    std::vector<QuadSurf> geo;
    std::vector<int> owner;
    bool orbit_ok = true, rational_ok = true, valid_ok = true;
    for (size_t o = 0; o < orbs.size(); ++o) {
        if (!orbs[o].valid) valid_ok = false;
        if (orbs[o].orbit_size == 1) {
            for (const auto& row : orbs[o].V) for (const auto& x : row) if (!x.is_f13()) rational_ok = false;
        } else {
            SurfKey k0 = surf_key(orbs[o]), k1 = surf_key(frob_surf(orbs[o], 1)), k2 = surf_key(frob_surf(orbs[o], 2));
            if (k0 == k1 || k1 == k2 || k0 == k2) orbit_ok = false;
        }
        for (int k = 0; k < orbs[o].orbit_size; ++k) { geo.push_back(frob_surf(orbs[o], k)); owner.push_back(static_cast<int>(o)); }
    }
    std::set<SurfKey> keys;
    for (const auto& S : geo) keys.insert(surf_key(S));
    bool distinct = keys.size() == geo.size();
    std::vector<Term> terms = sextic_terms(F);
    int on_X = 0;
    for (const auto& S : geo) {
        bool all0 = true;
        for (int a = 0; a < 7 && all0; ++a) for (int b = 0; b < 7 && all0; ++b) {
            FP3 s1, t1, u1, v1; p1_grid(a, 7, s1, t1); p1_grid(b, 7, u1, v1);
            if (!eval_terms3(terms, surf_point(S, s1, t1, u1, v1)).is_zero()) all0 = false;
        }
        on_X += all0;
    }
    int n13 = 0, n3 = 0;
    for (const auto& S : orbs) (S.orbit_size == 1 ? n13 : n3)++;
    bool surf_ok = valid_ok && rational_ok && orbit_ok && distinct && on_X == static_cast<int>(geo.size());
    ok &= surf_ok;
    js << "  \"orbits\": " << orbs.size() << ", \"f13_orbits\": " << n13 << ", \"fp3_orbits\": " << n3 << ", \"geometric_surfaces\": " << geo.size() << ",\n";
    js << "  \"surfaces_valid\": " << (valid_ok ? "true" : "false") << ", \"rational_orbits_defined_over_F13\": " << (rational_ok ? "true" : "false")
       << ", \"fp3_orbits_have_3_distinct_conjugates\": " << (orbit_ok ? "true" : "false") << ", \"pairwise_distinct\": " << (distinct ? "true" : "false")
       << ", \"surfaces_on_X\": " << on_X << ",\n";
    std::cout << "[surfaces] orbits=" << orbs.size() << " geometric=" << geo.size() << " on_X=" << on_X << " distinct=" << distinct << " (" << secs() << "s)\n";
    // --- h_Z, nb ------------------------------------------------------------------------------
    RREF462 rr;
    for (const auto& S : orbs) insert_surface_conditions(S, rr);
    int hZ = rr.rk;
    NBResult nbr = compute_nb_rank(orbs, F);
    int eproj = hZ - 35 - nbr.nb_rk;
    ok &= (hZ == 461) && nbr.smooth_on_Z;
    js << "  \"h_Z\": " << hZ << ", \"dim_I_Z_6\": " << 462 - hZ << ", \"nb_rk\": " << nbr.nb_rk << ", \"smooth_along_Z_grid\": " << (nbr.smooth_on_Z ? "true" : "false")
       << ", \"e_proj\": " << eproj << ",\n";
    std::cout << "[h_Z] " << hZ << " nb_rk=" << nbr.nb_rk << " e_proj=" << eproj << " (" << secs() << "s)\n";
    // --- Jacobian ring -----------------------------------------------------------------------
    JacobianRing JR;
    bool smooth = JR.build(F);
    js << "  \"smooth_R25_zero\": " << (smooth ? "true" : "false") << ", \"R_dims\": [";
    for (int d = 0; d <= 25; ++d) js << JR.r_dim[d] << (d < 25 ? "," : "");
    js << "],\n";
    ok &= smooth;
    std::cout << "[jacobian ring] smooth=" << smooth << " (" << secs() << "s)\n";
    // --- catalecticants and automorphisms ------------------------------------------------------
    int cat[3]{};
    {
        const int fact[7] = {1, 1, 2, 6, 24, 120, 720};
        for (int d = 1; d <= 3; ++d) {
            const auto& Md = mons()[d];
            std::vector<std::vector<int>> rows;
            for (const auto& a : Md) {
                std::vector<int> r(mons()[6 - d].size(), 0);
                for (const auto& t : terms) {
                    bool okd = true; Mon rm{}; int mult = t.c;
                    for (int k = 0; k < 6; ++k) { if (t.m[k] < a[k]) { okd = false; break; } rm[k] = t.m[k] - a[k]; mult = md(mult * fact[t.m[k]] * INV13[md(fact[rm[k]])]); }
                    if (okd) r[mon_index(rm)] = md(r[mon_index(rm)] + mult);
                }
                rows.push_back(r);
            }
            cat[d - 1] = rank13(rows);
        }
    }
    int lie = -1;
    {
        std::vector<std::vector<int>> rows;
        for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) {
            std::vector<int> r(462, 0);
            for (const auto& t : terms) if (t.m[i] > 0) { Mon nm = t.m; nm[i] -= 1; nm[j] += 1; int id = mon_index(nm); r[id] = md(r[id] + t.c * t.m[i]); }
            rows.push_back(r);
        }
        // Lie(Aut X) = {A in gl_6 : A.F in k F} / scalars has dimension 36 - rank{x_j dF/dx_i}.
        lie = 36 - rank13(rows);
    }
    js << "  \"catalecticant_ranks\": [" << cat[0] << "," << cat[1] << "," << cat[2] << "], \"lie_aut_dim\": " << lie << ",\n";
    // Catalecticant ranks are reported (the Wave 2f witness had [6, 21, 56]); they are not a pass condition.
    ok &= (lie == 0);
    std::cout << "[cat] " << cat[0] << "," << cat[1] << "," << cat[2] << " lie=" << lie << "\n";
    // --- per orbit: decomposition, MFs, KL classes, residue identity ----------------------------
    std::mt19937 wr(4260);
    std::vector<int> weights(orbs.size());
    for (auto& w : weights) w = 1 + static_cast<int>(wr() % 12);
    std::vector<std::vector<int>> Pm(orbs.size());
    std::vector<std::vector<int>> lam(orbs.size());
    std::vector<int> kappa_rat(orbs.size(), 0);
    // Optional target class in residue normalization (Wave 2i): P_target = sum_o rw_o P_o / kappa_o, i.e. the
    // det Jac weights are w_o = rw_o / kappa_o; then soc(P_target h) = sum_o rw_o phi_o(h).
    std::vector<long long> rw;
    try { rw = json_int_array(s, "residue_weights"); } catch (...) { rw.clear(); }
    bool mf_ok = true, weil_ok = true, fault_caught = true, res_ok = true, str_ok = true, hank32 = true;
    FP3 str_ratio{};
    bool have_ratio = false;
    js << "  \"orbit_reports\": [\n";
    for (size_t o = 0; o < orbs.size(); ++o) {
        const auto& S = orbs[o];
        SurfDecomp D = decompose(F, S);
        bool m4 = D.ok && verify_koszul4(F, D);
        bool m4bad = D.ok && !verify_koszul4(F, D, true);
        bool m12 = true, m12bad = true;
        if (S.orbit_size == 3) { m12 = D.ok && verify_weil12(F, D); m12bad = D.ok && !verify_weil12(F, D, true); }
        mf_ok &= m4; weil_ok &= m12; fault_caught &= (m4bad && m12bad);
        HPoly J = D.ok ? jacobian_det(D) : HPoly(12);
        // supertrace proportionality at 3 random F_{13^3} points
        std::mt19937 pr(static_cast<uint32_t>(1000 + o));
        bool this_str = D.ok;
        for (int rep = 0; rep < 3 && this_str; ++rep) {
            Vec6 x; for (auto& c : x) c = FP3::from_id(static_cast<int>(pr() % 2197));
            FP3 jv = hp_eval(J, x);
            FP3 sv = koszul_supertrace6(D, x);
            if (jv.is_zero()) { if (!sv.is_zero()) this_str = false; continue; }
            FP3 ratio = mul(sv, inv(jv));
            if (!have_ratio) { str_ratio = ratio; have_ratio = true; }
            else if (ratio != str_ratio) this_str = false;
        }
        str_ok &= this_str;
        // trace to F_13: Tr(c0 + c1 t + c2 t^2) = 3 c0 (Tr t = Tr t^2 = 0)
        std::vector<int> P(6188, 0);
        for (int i = 0; i < 6188; ++i) P[i] = S.orbit_size == 1 ? J.c[i].c0 : md(3 * J.c[i].c0);
        if (S.orbit_size == 1) for (int i = 0; i < 6188; ++i) if (!J.c[i].is_f13()) this_str = false;   // rational orbit: class over F_13
        Pm[o] = P;
        // residue identity
        bool ridt = false;
        std::string kappa_s = "null";
        if (smooth && D.ok) {
            auto vP = JR.project(P, 12);
            lam[o] = socle_functional(JR, vP);
            Residue Rz = residue_functional(S, D);
            if (Rz.ok) {
                const auto& M12 = mons()[12];
                std::vector<FP3> phi(6188);
                std::vector<std::vector<FP3>> vals(Rz.pts.size());
                for (size_t g = 0; g < Rz.pts.size(); ++g) vals[g] = mon_values(Rz.pts[g], 12);
                for (size_t i = 0; i < M12.size(); ++i) { FP3 a{}; for (size_t g = 0; g < Rz.pts.size(); ++g) if (!Rz.c[g].is_zero()) a = add(a, mul(Rz.c[g], vals[g][i])); phi[i] = a; }
                if (S.orbit_size == 1) {
                    int kap = -1;
                    for (int i = 0; i < 6188 && kap < 0; ++i) if (!phi[i].is_zero()) kap = md(lam[o][i] * INV13[phi[i].c0]);
                    ridt = kap > 0;
                    for (int i = 0; i < 6188 && ridt; ++i) if (md(kap * phi[i].c0) != lam[o][i] || !phi[i].is_f13()) ridt = false;
                    kappa_s = std::to_string(kap);
                    if (ridt) kappa_rat[o] = kap;
                } else {
                    // lambda(h) = Tr(kappa * phi(h)) = 3 * (kappa * phi(h)).c0: linear in kappa's 3 coordinates.
                    auto coef = [&](const FP3& ph, int comp) { FP3 e = comp == 0 ? FP3{1, 0, 0} : (comp == 1 ? FP3{0, 1, 0} : FP3{0, 0, 1}); return md(3 * mul(e, ph).c0); };
                    std::vector<std::vector<int>> A;
                    std::vector<int> bvec;
                    for (int i = 0; i < 6188 && A.size() < 40; ++i) if (!phi[i].is_zero()) { A.push_back({coef(phi[i], 0), coef(phi[i], 1), coef(phi[i], 2), lam[o][i]}); }
                    // solve 3 unknowns by elimination on the augmented rows
                    int rk = 0; int pc[3] = {-1, -1, -1};
                    for (int c = 0; c < 3; ++c) {
                        int piv = -1;
                        for (size_t r = rk; r < A.size(); ++r) if (md(A[r][c])) { piv = static_cast<int>(r); break; }
                        if (piv < 0) continue;
                        std::swap(A[rk], A[piv]);
                        int iv = INV13[md(A[rk][c])];
                        for (int j = 0; j < 4; ++j) A[rk][j] = md(A[rk][j] * iv);
                        for (size_t r = 0; r < A.size(); ++r) if (static_cast<int>(r) != rk && md(A[r][c])) { int f = md(A[r][c]); for (int j = 0; j < 4; ++j) A[r][j] = md(A[r][j] - f * A[rk][j]); }
                        pc[rk++] = c;
                    }
                    if (rk == 3) {
                        FP3 kap = {A[0][3], A[1][3], A[2][3]};
                        ridt = !kap.is_zero();
                        for (int i = 0; i < 6188 && ridt; ++i) if (md(3 * mul(kap, phi[i]).c0) != lam[o][i]) ridt = false;
                        kappa_s = "[" + std::to_string(kap.c0) + "," + std::to_string(kap.c1) + "," + std::to_string(kap.c2) + "]";
                    }
                }
                // Hankel rank of the residue functional on S_6 x S_6 must be 32 = dim (S/(f,g))_6.
                const auto& M6 = mons()[6];
                std::vector<std::vector<FP3>> H(462, std::vector<FP3>(462));
                for (int a = 0; a < 462; ++a) for (int b = a; b < 462; ++b) { FP3 v = phi[mon_index(mon_mul(M6[a], M6[b]))]; H[a][b] = H[b][a] = v; }
                int rkH = 0;
                for (int c = 0; c < 462 && rkH < 462; ++c) {
                    int piv = -1;
                    for (int r = rkH; r < 462; ++r) if (!H[r][c].is_zero()) { piv = r; break; }
                    if (piv < 0) continue;
                    std::swap(H[rkH], H[piv]);
                    FP3 iv = inv(H[rkH][c]);
                    for (int j = c; j < 462; ++j) H[rkH][j] = mul(H[rkH][j], iv);
                    for (int r = rkH + 1; r < 462; ++r) if (!H[r][c].is_zero()) { FP3 f = H[r][c]; for (int j = c; j < 462; ++j) H[r][j] = sub(H[r][j], mul(f, H[rkH][j])); }
                    ++rkH;
                }
                if (rkH != 32) hank32 = false;
            }
            res_ok &= ridt;
        }
        js << "    {\"orbit\": " << o << ", \"size\": " << S.orbit_size << ", \"division_exact\": " << (D.ok ? "true" : "false")
           << ", \"mf4_AB_BA_F\": " << (m4 ? "true" : "false") << ", \"mf12_weil\": " << (S.orbit_size == 3 ? (m12 ? "true" : "false") : "null")
           << ", \"planted_mf_fault_detected\": " << ((m4bad && m12bad) ? "true" : "false") << ", \"supertrace_prop\": " << (this_str ? "true" : "false")
           << ", \"residue_identity\": " << (ridt ? "true" : "false") << ", \"kappa\": " << kappa_s << "}" << (o + 1 < orbs.size() ? ",\n" : "\n");
        std::cout << "[orbit " << o << "] size=" << S.orbit_size << " div=" << D.ok << " mf4=" << m4 << " mf12=" << m12 << " fault=" << (m4bad && m12bad)
                  << " str=" << this_str << " residue=" << ridt << " (" << secs() << "s)\n";
    }
    js << "  ],\n";
    js << "  \"all_mf4\": " << (mf_ok ? "true" : "false") << ", \"all_weil12\": " << (weil_ok ? "true" : "false") << ", \"all_mf_faults_detected\": " << (fault_caught ? "true" : "false")
       << ", \"supertrace_over_detJac_constant\": " << (str_ok ? "true" : "false") << ", \"supertrace_ratio\": [" << str_ratio.c0 << "," << str_ratio.c1 << "," << str_ratio.c2 << "]"
       << ", \"all_residue_identities\": " << (res_ok ? "true" : "false") << ", \"all_surface_hankel_rank_32\": " << (hank32 ? "true" : "false") << ",\n";
    ok &= mf_ok && weil_ok && fault_caught && str_ok && res_ok && hank32;
    // --- P_target and ranks ------------------------------------------------------------------
    bool rw_used = false;
    if (rw.size() == orbs.size()) {
        bool all_k = true;
        for (size_t o = 0; o < orbs.size(); ++o) if (orbs[o].orbit_size != 1 || kappa_rat[o] == 0 || md(static_cast<int>(rw[o])) == 0) all_k = false;
        if (all_k) { for (size_t o = 0; o < orbs.size(); ++o) weights[o] = md(static_cast<int>(rw[o])) * INV13[kappa_rat[o]] % 13; rw_used = true; }
        else ok = false;
    }
    js << "  \"residue_weights_used\": " << (rw_used ? "true" : "false") << ",\n";
    std::vector<int> Pt(6188, 0);
    for (size_t o = 0; o < orbs.size(); ++o) for (int i = 0; i < 6188; ++i) Pt[i] = (Pt[i] + weights[o] * Pm[o][i]) % 13;
    int mult[7]{};
    int colrank = -1, hank = -1;
    if (smooth) {
        auto vP = JR.project(Pt, 12);
        for (int d = 0; d <= 6; ++d) mult[d] = JR.mult_rank(vP, 12, d);
        std::vector<std::vector<int>> cols;
        for (size_t o = 0; o < orbs.size(); ++o) { auto v = JR.project(Pm[o], 12); cols.push_back(std::vector<int>(v.begin(), v.end())); }
        colrank = rank13(cols);
        std::vector<int> lt(6188, 0);
        for (size_t o = 0; o < orbs.size(); ++o) for (int i = 0; i < 6188; ++i) lt[i] = (lt[i] + weights[o] * lam[o][i]) % 13;
        const auto& M6 = mons()[6];
        std::vector<std::vector<int>> H(462, std::vector<int>(462));
        for (int a = 0; a < 462; ++a) for (int b = 0; b < 462; ++b) H[a][b] = lt[mon_index(mon_mul(M6[a], M6[b]))];
        hank = rank13(H);
    }
    js << "  \"P_target_mult_ranks_d0_to_d6\": [";
    for (int d = 0; d <= 6; ++d) js << mult[d] << (d < 6 ? "," : "");
    js << "], \"rank_H_P\": " << mult[6] << ", \"rank_H_P_via_hankel\": " << hank << ", \"orbit_class_rank_in_R12\": " << colrank << ",\n";
    ok &= (hank == mult[6]) && (colrank == static_cast<int>(orbs.size()));
    std::cout << "[P_target] mult ranks d6=" << mult[6] << " hankel=" << hank << " colrank=" << colrank << " (" << secs() << "s)\n";
    // --- blind inputs ------------------------------------------------------------------------
    std::vector<int> Fv(F.begin(), F.end());
    { std::ofstream f(outdir + "/blind_input_plain.txt"); f << write_terms(Fv, 6) << write_terms(Pt, 12); }
    std::mt19937 gr(static_cast<uint32_t>(scramble_seed));
    Mat6 g = random_dense_gl6(gr);
    int dg = det13(g);
    auto Fg = substitute_deg(Fv, 6, g);
    auto Pg = substitute_deg(Pt, 12, g);
    for (auto& c : Pg) c = md(c * dg);
    { std::ofstream f(outdir + "/blind_input_scrambled.txt"); f << write_terms(Fg, 6) << write_terms(Pg, 12); }
    // planted zero weights on the first F_13 orbit and the first F_{13^3} orbit
    std::vector<int> w0 = weights;
    int z13 = -1, z3 = -1;
    for (size_t o = 0; o < orbs.size(); ++o) { if (orbs[o].orbit_size == 1 && z13 < 0) z13 = static_cast<int>(o); if (orbs[o].orbit_size == 3 && z3 < 0) z3 = static_cast<int>(o); }
    if (z13 >= 0) w0[z13] = 0;
    if (z3 >= 0) w0[z3] = 0;
    std::vector<int> Pz(6188, 0);
    for (size_t o = 0; o < orbs.size(); ++o) for (int i = 0; i < 6188; ++i) Pz[i] = (Pz[i] + w0[o] * Pm[o][i]) % 13;
    auto Pzg = substitute_deg(Pz, 12, g);
    for (auto& c : Pzg) c = md(c * dg);
    { std::ofstream f(outdir + "/blind_input_scrambled_zero_weights.txt"); f << write_terms(Fg, 6) << write_terms(Pzg, 12); }
    // planted non-algebraic perturbation: add a random degree-12 form
    std::vector<int> Pn = Pg;
    std::mt19937 nr(99);
    for (int t = 0; t < 40; ++t) { int i = static_cast<int>(nr() % 6188); Pn[i] = md(Pn[i] + 1 + static_cast<int>(nr() % 12)); }
    { std::ofstream f(outdir + "/blind_input_scrambled_fault.txt"); f << write_terms(Fg, 6) << write_terms(Pn, 12); }
    // expected surfaces in scrambled coordinates: V' = g^{-1} V
    Mat6 gi = inverse13(g);
    std::ofstream fe(outdir + "/blind_expected.json");
    fe << "{\n  \"scramble_seed\": " << scramble_seed << ",\n  \"det_g\": " << dg << ",\n  \"weights\": [";
    for (size_t o = 0; o < orbs.size(); ++o) fe << weights[o] << (o + 1 < orbs.size() ? "," : "");
    fe << "],\n  \"zero_weight_orbits\": [" << z13 << "," << z3 << "],\n  \"orbit_sizes\": [";
    for (size_t o = 0; o < orbs.size(); ++o) fe << orbs[o].orbit_size << (o + 1 < orbs.size() ? "," : "");
    fe << "],\n  \"scrambled_keys\": [\n";
    for (size_t o = 0; o < orbs.size(); ++o) {
        std::array<Vec6, 4> Vp{};
        for (int r = 0; r < 4; ++r) for (int i = 0; i < 6; ++i) { FP3 a{}; for (int j = 0; j < 6; ++j) a = add(a, scale(orbs[o].V[r][j], gi[i][j])); Vp[r][i] = a; }
        QuadSurf Sg = make_quadsurf(Vp, orbs[o].orbit_size);
        fe << "    \"" << key_string(surf_key(Sg)) << "\"" << (o + 1 < orbs.size() ? ",\n" : "\n");
    }
    fe << "  ]\n}\n";
    js << "  \"weights\": [";
    for (size_t o = 0; o < orbs.size(); ++o) js << weights[o] << (o + 1 < orbs.size() ? "," : "");
    js << "],\n  \"scramble_det_g\": " << dg << ",\n  \"seconds\": " << secs() << ",\n  \"all_checks_pass\": " << (ok ? "true" : "false") << "\n}\n";
    { std::ofstream f(outdir + "/verify426.json"); f << js.str(); }
    std::cout << "{\"all_checks_pass\":" << (ok ? "true" : "false") << ",\"h_Z\":" << hZ << ",\"nb_rk\":" << nbr.nb_rk << ",\"rank_H_P\":" << mult[6]
              << ",\"smooth\":" << (smooth ? "true" : "false") << ",\"seconds\":" << secs() << "}\n";
    return ok ? 0 : 1;
}

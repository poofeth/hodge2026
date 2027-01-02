// quick426.cpp  (Wave 2i Thread 5i)
// Fast witness certificate (used by verify_wave2i_t5i.py --quick and default). From the witness JSON only:
//   1. every surface is a valid split quadric surface over F_13 and the surfaces are pairwise distinct;
//   2. F vanishes on the 7x7 grid of every surface (so F restricted to S, a (6,6) form, is zero);
//   3. h_Z = rank of the 7x7 grid conditions on S_6 = 461 and F spans (I_Z)_6;
//   4. nb = rank of S_6 -> (+)_S (S/(L1,L2,q,Q1,Q2,G4))_6 = 426 (joint normal-bundle rank);
//   5. exact division F = L1 Q1 + L2 Q2 + q G4 for every surface;
//   6. the residue functional phi_S of S/(L1,L2,q,Q1,Q2,G4) in degree 12 (13x13 grid, nullity 1) and the
//      rank 32 of its Hankel form on S_6;
//   7. rank of the Hankel form sum_S w_S phi_S(m_a m_b) on S_6 x S_6. By the residue identity
//      soc_R(P_S h) = kappa_S phi_S(h) (checked by verify426 in default mode) this is rank(H_P) for the
//      algebraic class P = sum_S (w_S / kappa_S) P_S; J_6 lies in its kernel, so rank 426 means Ann_R(P)_6 = 0.
// The Jacobian ring (smoothness R_25 = 0) is not computed here; verify426 does that.
// Usage: quick426 --witness W.json [--weights w1,w2,...] [--out OUT.json]
#include "ff13.hpp"
#include "quadsurf.hpp"
#include "kl426.hpp"

#include <chrono>
#include <iostream>

using namespace h41;

int main(int argc, char** argv) {
    std::cout << std::unitbuf;
    std::string witness, out, wstr;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto nxt = [&]() { return std::string(argv[++i]); };
        if (a == "--witness") witness = nxt();
        else if (a == "--out") out = nxt();
        else if (a == "--weights") wstr = nxt();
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
    bool rational = true;
    for (size_t o = 0; o < osz.size(); ++o) {
        std::array<Vec6, 4> V{};
        for (int r = 0; r < 4; ++r) for (int c = 0; c < 6; ++c) {
            size_t b = o * 72 + r * 18 + c * 3;
            V[r][c] = {static_cast<int>(ov[b]), static_cast<int>(ov[b + 1]), static_cast<int>(ov[b + 2])};
            if (!V[r][c].is_f13() || osz[o] != 1) rational = false;
        }
        orbs.push_back(make_quadsurf(V, static_cast<int>(osz[o])));
    }
    int n = static_cast<int>(orbs.size());
    std::vector<int> w(n, 1);
    if (!wstr.empty()) {
        std::stringstream ss(wstr); std::string tok; int i = 0;
        while (std::getline(ss, tok, ',') && i < n) w[i++] = md(std::stoi(tok));
    } else {
        std::vector<long long> rw;
        try { rw = json_int_array(s, "residue_weights"); } catch (...) { rw.clear(); }
        if (static_cast<int>(rw.size()) == n) { for (int i = 0; i < n; ++i) w[i] = md(static_cast<int>(rw[i])); }
        else { std::mt19937 wr(20270101u); for (auto& x : w) x = 1 + static_cast<int>(wr() % 12); }
    }
    bool ok = rational;
    // 1-2
    bool valid = true, distinct = true, on_X = true;
    std::set<SurfKey> keys;
    auto terms = sextic_terms(F);
    for (const auto& S : orbs) {
        if (!S.valid) valid = false;
        if (!keys.insert(surf_key(S)).second) distinct = false;
        for (int a = 0; a < 7; ++a) for (int b = 0; b < 7; ++b) {
            FP3 st, tt, ut, vt; p1_grid(a, 7, st, tt); p1_grid(b, 7, ut, vt);
            if (!eval_terms3(terms, surf_point(S, st, tt, ut, vt)).is_zero()) on_X = false;
        }
    }
    ok &= valid && distinct && on_X;
    std::cout << "[surfaces] n=" << n << " rational=" << rational << " valid=" << valid << " distinct=" << distinct << " on_X=" << on_X << " (" << secs() << " s)\n";
    // 3
    RREF462 rr;
    for (const auto& S : orbs) insert_surface_conditions(S, rr);
    int hZ = rr.rk;
    std::mt19937 r1(1);
    Sextic Fu = rr.random_nullvec(r1);
    // F spans (I_Z)_6 iff hZ = 461 and Fu is proportional to F
    bool prop = hZ == 461;
    {
        int iF = -1;
        for (int i = 0; i < 462; ++i) if (F[i]) { iF = i; break; }
        if (iF < 0 || !Fu[iF]) prop = false;
        else {
            int lam = F[iF] * INV13[Fu[iF]] % 13;
            for (int i = 0; i < 462; ++i) if (md(Fu[i] * lam) != F[i]) prop = false;
        }
    }
    ok &= prop;
    // 4
    NBResult nbr = compute_nb_rank(orbs, F);
    ok &= nbr.smooth_on_Z && nbr.nb_rk == 426;
    std::cout << "[h_Z] " << hZ << " unique_F=" << prop << " nb=" << nbr.nb_rk << " e_proj=" << (hZ - 35 - nbr.nb_rk) << " (" << secs() << " s)\n";
    // 5-6
    const auto& M6 = mons()[6];
    std::vector<std::vector<uint8_t>> ev;      // rows: grid points of all surfaces, values of the 462 sextic monomials
    std::vector<int> dw;                        // diagonal weights w_S * c_{S,g}
    bool all_div = true, all_res = true, all_h32 = true;
    std::vector<int> hank_each;
    for (int o = 0; o < n; ++o) {
        SurfDecomp D = decompose(F, orbs[o]);
        if (!D.ok) { all_div = false; continue; }
        Residue R = residue_functional(orbs[o], D);
        if (!R.ok) { all_res = false; continue; }
        std::vector<std::vector<uint8_t>> evs;
        std::vector<int> cs;
        for (size_t g = 0; g < R.pts.size(); ++g) {
            if (!R.c[g].is_f13()) { all_res = false; break; }
            if (!R.c[g].c0) continue;
            auto vals = mon_values(R.pts[g], 6);
            std::vector<uint8_t> row(462);
            for (int i = 0; i < 462; ++i) row[i] = static_cast<uint8_t>(vals[i].c0);
            evs.push_back(row);
            cs.push_back(R.c[g].c0);
        }
        // single-surface Hankel rank
        std::vector<std::vector<int>> H(462, std::vector<int>(462, 0));
        for (size_t g = 0; g < evs.size(); ++g) {
            int c = cs[g];
            for (int a = 0; a < 462; ++a) if (evs[g][a]) {
                int ca = c * evs[g][a] % 13;
                for (int b = 0; b < 462; ++b) if (evs[g][b]) H[a][b] = (H[a][b] + ca * evs[g][b]) % 13;
            }
        }
        int hr = rank13(H);
        hank_each.push_back(hr);
        if (hr != 32) all_h32 = false;
        for (size_t g = 0; g < evs.size(); ++g) { ev.push_back(evs[g]); dw.push_back(w[o] * cs[g] % 13); }
        (void)M6;
    }
    ok &= all_div && all_res && all_h32;
    std::cout << "[residues] divisions=" << all_div << " residues=" << all_res << " hankel32=" << all_h32 << " (" << secs() << " s)\n";
    // 7
    std::vector<std::vector<int>> H(462, std::vector<int>(462, 0));
    for (size_t g = 0; g < ev.size(); ++g) {
        int c = dw[g];
        if (!c) continue;
        for (int a = 0; a < 462; ++a) if (ev[g][a]) {
            int ca = c * ev[g][a] % 13;
            for (int b = a; b < 462; ++b) if (ev[g][b]) H[a][b] = (H[a][b] + ca * ev[g][b]) % 13;
        }
    }
    for (int a = 0; a < 462; ++a) for (int b = 0; b < a; ++b) H[a][b] = H[b][a];
    int hank = rank13(H);
    int rankHP = hank;   // J_6 (dim 36) is in the kernel since phi_S kills J(F)_12, so this is rank on R_6
    ok &= rankHP == 426;
    std::cout << "[H_P] hankel rank on S_6 = " << hank << " -> rank(H_P : R_6 -> R_18) = " << rankHP << "/426 (" << secs() << " s)\n";
    std::ostringstream js;
    js << "{\n  \"witness\": \"" << witness << "\",\n  \"surfaces\": " << n << ",\n  \"all_f13_rational\": " << (rational ? "true" : "false")
       << ",\n  \"valid\": " << (valid ? "true" : "false") << ",\n  \"pairwise_distinct\": " << (distinct ? "true" : "false")
       << ",\n  \"surfaces_on_X\": " << (on_X ? "true" : "false") << ",\n  \"h_Z\": " << hZ << ",\n  \"F_spans_I_Z_6\": " << (prop ? "true" : "false")
       << ",\n  \"nb_rk\": " << nbr.nb_rk << ",\n  \"e_proj\": " << (hZ - 35 - nbr.nb_rk) << ",\n  \"all_divisions_exact\": " << (all_div ? "true" : "false")
       << ",\n  \"all_residue_functionals_nullity_1\": " << (all_res ? "true" : "false") << ",\n  \"surface_hankel_ranks\": [";
    for (size_t i = 0; i < hank_each.size(); ++i) js << hank_each[i] << (i + 1 < hank_each.size() ? "," : "");
    js << "],\n  \"weights\": [";
    for (int i = 0; i < n; ++i) js << w[i] << (i + 1 < n ? "," : "");
    js << "],\n  \"residue_hankel_rank_S6\": " << hank << ",\n  \"rank_H_P_residue_class\": " << rankHP << ",\n  \"seconds\": " << secs()
       << ",\n  \"all_checks_pass\": " << (ok ? "true" : "false") << "\n}\n";
    if (!out.empty()) { std::ofstream f(out); f << js.str(); }
    std::cout << "{\"all_checks_pass\":" << (ok ? "true" : "false") << ",\"h_Z\":" << hZ << ",\"nb_rk\":" << nbr.nb_rk << ",\"rank_H_P\":" << rankHP << "}\n";
    return ok ? 0 : 1;
}

// hensel13.cpp  (Task 1.3)
// Explicit 13-adic Hensel lift of the 14 quadric surfaces and of the unique sextic, in a gauge slice
// of Inc, followed by the lifted Koszul matrix factorisations.
//
// Stage A   the 531 incidence equations in 664 variables. Their Jacobian at the witness has full row
//           rank 531 over F_13, so 531 pivot variables are solved for while the remaining 133 (the
//           gauge slice: 98 Segre reparametrisation coordinates plus the 35 of PGL_6) are frozen at
//           their witness residues. Newton with a fixed lifted Jacobian gains one 13-adic digit per
//           step.
// Stage B   the 461 selected sextic equations are linear in the 461 free sextic coefficients with an
//           invertible 461 x 461 block, so F_k is obtained by one exact solve; all 686 equations are
//           then checked, which is the implication lemma verified a second time at every precision.
// Stage C   for each surface the exact division F_k = L1 Q1 + L2 Q2 + q G4 modulo 13^k and the 8x8
//           Koszul operator with Q^2 = F_k I_8.
//
// Usage: hensel13 --witness <json> [--K 8] [--json <out>] [--dump <json>] [--controls]
#include "kl_lift.hpp"
#include "select.hpp"

#include <chrono>
#include <cstring>

using namespace w2j;
using zl::u64;

static double now_s() {
    using namespace std::chrono;
    return duration_cast<duration<double>>(steady_clock::now().time_since_epoch()).count();
}

static int min_val(const std::vector<u64>& v) {
    int m = zl::g_K;
    for (u64 x : v) m = std::min(m, zl::zval(x));
    return m;
}

int main(int argc, char** argv) {
    std::string wpath, jsonout, dumpout;
    int K = 8;
    bool controls = false;
    for (int i = 1; i < argc; ++i) {
        if (!std::strcmp(argv[i], "--witness") && i + 1 < argc) wpath = argv[++i];
        else if (!std::strcmp(argv[i], "--json") && i + 1 < argc) jsonout = argv[++i];
        else if (!std::strcmp(argv[i], "--dump") && i + 1 < argc) dumpout = argv[++i];
        else if (!std::strcmp(argv[i], "--K") && i + 1 < argc) K = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--controls")) controls = true;
    }
    if (wpath.empty()) { std::fprintf(stderr, "need --witness\n"); return 2; }
    double t0 = now_s();
    bool ok = true;

    // ---- layout and pivots over F_13 -------------------------------------------------------
    zl::set_precision(1);
    Witness W = read_witness(wpath);
    Extraction E = extract(W);
    Selection SEL = select_equations(E);
    std::printf("surfaces %d, lines %d, point incidences %d (degree %d), overlap rank %d, selected %d\n",
                E.sc.ns, E.n_lines, E.n_pts_incid, E.n_pt_deg, SEL.total_overlap_rank, SEL.total_selected);
    if (!SEL.lemma_ok) { std::printf("implication lemma matrices are not invertible\n"); return 1; }

    IncBuilder B1;
    B1.sc = E.sc; B1.cfg = E.cfg; B1.refresh();
    auto cfgrows = B1.cfg_equations();
    std::vector<int> pivc, pivr;
    {
        zl::F13Elim El(static_cast<int>(cfgrows.size()), E.sc.nvar_cfg);
        for (size_t r = 0; r < cfgrows.size(); ++r) for (auto& [c, v] : cfgrows[r].grad) El.set(static_cast<int>(r), c, v);
        int rk = El.eliminate();
        pivc = El.piv_col; pivr = El.piv_row;
        std::printf("stage A: %zu equations, %d variables, rank %d, gauge slice dimension %d\n",
                    cfgrows.size(), E.sc.nvar_cfg, rk, E.sc.nvar_cfg - rk);
        if (rk != static_cast<int>(cfgrows.size())) { std::printf("Jacobian is not of full row rank\n"); return 1; }
    }
    int nsolve = static_cast<int>(pivc.size());
    std::vector<int> is_piv(E.sc.nvar_cfg, -1);
    for (int i = 0; i < nsolve; ++i) is_piv[pivc[i]] = i;

    // ---- stage A: Newton in Z / 13^K ----------------------------------------------------------
    zl::set_precision(K);
    IncBuilder B;
    B.sc = E.sc;
    B.cfg.x.assign(E.sc.nvar, 0);
    for (int c = 0; c < E.sc.nvar; ++c) B.cfg.x[c] = E.cfg.x[c] % 13;    // the constant lift of the witness
    B.refresh();

    // residual of the constant lift, a control showing the lift does real work
    auto r0 = B.cfg_values();
    int v0 = min_val(r0);
    std::printf("constant lift of the witness: minimum 13-adic valuation of the incidence residuals %d "
                "(so the naive lift already fails modulo 13^%d)\n", v0, v0 + 1);

    // Jacobian at the constant lift, restricted to the pivot columns
    double tA = now_s();
    zl::LUZ lu(nsolve);
    {
        auto rows = B.cfg_equations();
        // rows are indexed as produced, so the pivot rows recorded over F_13 address the same equations
        for (int i = 0; i < nsolve; ++i) {
            const auto& row = rows[pivr[i]];
            for (auto& [c, v] : row.grad) if (is_piv[c] >= 0) lu.at(i, is_piv[c]) = v;
        }
        if (!lu.factor()) { std::printf("pivot block is not invertible over Z/13^K\n"); return 1; }
    }
    std::printf("stage A: %d x %d pivot block factored over Z/13^%d  [%.1f s]\n", nsolve, nsolve, K, now_s() - tA);

    std::vector<int> valhist;
    for (int it = 0; it < 2 * K + 2; ++it) {
        auto rows = B.cfg_equations();
        std::vector<u64> rhs(nsolve);
        for (int i = 0; i < nsolve; ++i) rhs[i] = rows[pivr[i]].val;
        std::vector<u64> all(rows.size());
        for (size_t i = 0; i < rows.size(); ++i) all[i] = rows[i].val;
        int mv = min_val(all);
        valhist.push_back(mv);
        if (mv >= K) break;
        auto dx = lu.solve(rhs);
        for (int i = 0; i < nsolve; ++i) B.cfg.x[pivc[i]] = zl::zsub(B.cfg.x[pivc[i]], dx[i]);
        B.refresh();
    }
    auto rA = B.cfg_values();
    int vA = min_val(rA);
    std::printf("stage A: after %zu Newton steps the minimum residual valuation is %d (target %d)\n",
                valhist.size(), vA, K);
    ok = ok && (vA >= K);
    // the lift reduces to the witness
    bool redA = true;
    for (int c = 0; c < E.sc.nvar_cfg; ++c) if (B.cfg.x[c] % 13 != E.cfg.x[c] % 13) redA = false;
    std::printf("stage A: reduction modulo 13 equals the witness: %d\n", redA ? 1 : 0);
    ok = ok && redA;
    // frozen coordinates are unchanged
    int moved_frozen = 0;
    for (int c = 0; c < E.sc.nvar_cfg; ++c) if (is_piv[c] < 0 && B.cfg.x[c] != (E.cfg.x[c] % 13)) ++moved_frozen;
    std::printf("stage A: frozen gauge-slice coordinates moved: %d of %d\n", moved_frozen, E.sc.nvar_cfg - nsolve);
    ok = ok && (moved_frozen == 0);

    // ---- stage B: the sextic -------------------------------------------------------------------
    double tB = now_s();
    // selected sextic equations as a linear system in the 461 free coefficients
    int nf = E.sc.nvar - E.sc.nvar_cfg;
    zl::LUZ luF(nf);
    std::vector<u64> rhsF(nf, 0);
    {
        // zero out the sextic part, so the equation values are the inhomogeneous terms
        for (int c = E.sc.nvar_cfg; c < E.sc.nvar; ++c) B.cfg.x[c] = 0;
        B.refresh();
        std::vector<EqRow> rows;
        for (int i = 0; i < E.sc.ns; ++i) B.sextic_rows(i, rows);
        int r = 0;
        for (int i = 0; i < E.sc.ns; ++i)
            for (int k : SEL.selected[i]) {
                const EqRow& row = rows[49 * i + k];
                for (auto& [c, v] : row.grad) if (c >= E.sc.nvar_cfg) luF.at(r, c - E.sc.nvar_cfg) = v;
                rhsF[r] = zl::zneg(row.val);
                ++r;
            }
        if (r != nf) { std::printf("selected sextic equation count %d does not match %d unknowns\n", r, nf); return 1; }
        if (!luF.factor()) { std::printf("the 461 x 461 sextic block is not invertible\n"); return 1; }
    }
    {
        auto sol = luF.solve(rhsF);
        for (int c = E.sc.nvar_cfg; c < E.sc.nvar; ++c) B.cfg.x[c] = sol[c - E.sc.nvar_cfg];
        B.refresh();
    }
    std::printf("stage B: %d x %d sextic block solved over Z/13^%d  [%.1f s]\n", nf, nf, K, now_s() - tB);
    // all 686 sextic equations
    std::vector<EqRow> srows;
    for (int i = 0; i < E.sc.ns; ++i) B.sextic_rows(i, srows);
    int sextic_nonzero = 0, sextic_min_val = K;
    for (auto& r : srows) if (r.val) { ++sextic_nonzero; sextic_min_val = std::min(sextic_min_val, zl::zval(r.val)); }
    std::printf("stage B: sextic equations nonzero modulo 13^%d: %d of %zu\n", K, sextic_nonzero, srows.size());
    ok = ok && (sextic_nonzero == 0);
    bool redF = true;
    for (int mi = 0; mi < 462; ++mi) {
        u64 got = B.F[mi] % 13;
        u64 want = (mi == E.sc.m0) ? 1 : (E.cfg.x[E.sc.fvar_of_mon[mi]] % 13);
        if (got != want) redF = false;
    }
    std::printf("stage B: F_k reduces to the witness sextic modulo 13: %d\n", redF ? 1 : 0);
    ok = ok && redF;
    // the condition matrix annihilates F_k and keeps rank 461 with a unit minor
    int hz_unit_minor = 0;
    {
        zl::set_precision(1);
        std::vector<std::vector<int>> cols(462, std::vector<int>(49 * E.sc.ns, 0));
        for (int i = 0; i < E.sc.ns; ++i) {
            std::array<std::array<u64, 6>, 4> V{};
            for (int r = 0; r < 4; ++r) for (int c = 0; c < 6; ++c) V[r][c] = B.cfg.x[E.sc.var_V(i, r, c)] % 13;
            auto MB = mon_biforms(V, 6);
            for (int mi = 0; mi < 462; ++mi)
                for (int t = 0; t < 49; ++t) cols[mi][49 * i + t] = static_cast<int>(MB[6][mi].c[t] % 13);
        }
        zl::SpanF13 sp(49 * E.sc.ns);
        for (int mi = 0; mi < 462; ++mi) sp.insert(cols[mi]);
        hz_unit_minor = sp.rk;
        zl::set_precision(K);
    }
    std::printf("stage B: rank of the condition matrix modulo 13 is %d, so it has a %d x %d unit minor "
                "and (I_Z)_6 is free of rank 1 over Z/13^%d\n", hz_unit_minor, hz_unit_minor, hz_unit_minor, K);
    ok = ok && (hz_unit_minor == 461);

    // ---- stage C: Koszul matrix factorisations ---------------------------------------------------
    double tC = now_s();
    int mf_ok = 0, div_ok = 0;
    std::string mf_why;
    for (int i = 0; i < E.sc.ns; ++i) {
        std::array<std::array<u64, 6>, 4> V{};
        for (int r = 0; r < 4; ++r) for (int c = 0; c < 6; ++c) V[r][c] = B.cfg.x[E.sc.var_V(i, r, c)];
        ZSurf S = make_zsurf(V);
        ZDecomp D;
        try { D = zdecompose(B.F, S); }
        catch (const std::exception& ex) { std::printf("  surface %2d: exception (%s)\n", i, ex.what()); mf_why = ex.what(); continue; }
        if (!D.ok) { std::printf("  surface %2d: division refused (%s)\n", i, D.why.c_str()); mf_why = D.why; continue; }
        ++div_ok;
        auto C = verify_mf8(B.F, D);
        if (C.ok) ++mf_ok;
        else { std::printf("  surface %2d: factorisation refused (%s)\n", i, C.why.c_str()); mf_why = C.why; }
    }
    std::printf("stage C: exact divisions %d of %d, 8x8 factorisations Q^2 = F_k I_8 verified %d of %d  [%.1f s] %s\n",
                div_ok, E.sc.ns, mf_ok, E.sc.ns, now_s() - tC, mf_why.c_str());
    ok = ok && (div_ok == E.sc.ns) && (mf_ok == E.sc.ns);

    // ---- controls -----------------------------------------------------------------------------------
    int ctrl_F_nonzero = -1, ctrl_V_val = -1, ctrl_mf_fail = -1;
    if (controls) {
        // planted fault in F_k at level 13^(K-1)
        {
            IncBuilder Bp = B;
            u64 delta = zl::pow13(K - 1);
            int mi = (E.sc.m0 == 0) ? 1 : 0;
            Bp.cfg.x[E.sc.fvar_of_mon[mi]] = zl::zadd(Bp.cfg.x[E.sc.fvar_of_mon[mi]], delta);
            Bp.refresh();
            std::vector<EqRow> rr;
            for (int i = 0; i < E.sc.ns; ++i) Bp.sextic_rows(i, rr);
            ctrl_F_nonzero = 0;
            for (auto& r : rr) if (r.val) ++ctrl_F_nonzero;
            std::printf("control, F_k perturbed by 13^%d in one coefficient: %d of %zu sextic equations nonzero\n",
                        K - 1, ctrl_F_nonzero, rr.size());
            // the factorisation must break too
            std::array<std::array<u64, 6>, 4> V{};
            for (int r = 0; r < 4; ++r) for (int c = 0; c < 6; ++c) V[r][c] = B.cfg.x[E.sc.var_V(0, r, c)];
            ZSurf S = make_zsurf(V);
            auto D = zdecompose(Bp.F, S);
            ctrl_mf_fail = D.ok ? 0 : 1;
            std::printf("control, exact division of the perturbed sextic along S_1 refused: %d (%s)\n",
                        ctrl_mf_fail, D.why.c_str());
        }
        // planted fault in one lifted surface coordinate
        {
            IncBuilder Bp = B;
            u64 delta = zl::pow13(K - 3 > 0 ? K - 3 : 1);
            Bp.cfg.x[pivc[0]] = zl::zadd(Bp.cfg.x[pivc[0]], delta);
            Bp.refresh();
            auto rr = Bp.cfg_values();
            ctrl_V_val = min_val(rr);
            std::printf("control, one lifted coordinate perturbed by 13^%d: incidence residual valuation drops to %d\n",
                        K - 3 > 0 ? K - 3 : 1, ctrl_V_val);
        }
        // a corrupted Koszul entry is detected
        {
            std::array<std::array<u64, 6>, 4> V{};
            for (int r = 0; r < 4; ++r) for (int c = 0; c < 6; ++c) V[r][c] = B.cfg.x[E.sc.var_V(0, r, c)];
            ZSurf S = make_zsurf(V);
            auto D = zdecompose(B.F, S);
            auto C = verify_mf8(B.F, D, 4, zl::pow13(K - 1));
            std::printf("control, one Koszul entry corrupted by 13^%d: factorisation still valid %d (%s)\n",
                        K - 1, C.ok ? 1 : 0, C.why.c_str());
            ok = ok && !C.ok;
        }
    }

    double el = now_s() - t0;
    std::printf("all checks pass: %d   [%.1f s]\n", ok ? 1 : 0, el);

    // ---- dump the lift ---------------------------------------------------------------------------------
    if (!dumpout.empty()) {
        FILE* f = std::fopen(dumpout.c_str(), "w");
        std::fprintf(f, "{\n  \"prime\": 13,\n  \"K\": %d,\n  \"modulus\": %llu,\n", K, (unsigned long long)zl::g_mod);
        std::fprintf(f, "  \"witness\": \"%s\",\n", wpath.c_str());
        std::fprintf(f, "  \"surfaces_V\": [\n");
        for (int i = 0; i < E.sc.ns; ++i) {
            std::fprintf(f, "    [");
            for (int r = 0; r < 4; ++r) {
                std::fprintf(f, "%s[", r ? "," : "");
                for (int c = 0; c < 6; ++c) std::fprintf(f, "%s%llu", c ? "," : "", (unsigned long long)B.cfg.x[E.sc.var_V(i, r, c)]);
                std::fprintf(f, "]");
            }
            std::fprintf(f, "]%s\n", i + 1 < E.sc.ns ? "," : "");
        }
        std::fprintf(f, "  ],\n  \"F_coeffs\": [");
        for (int mi = 0; mi < 462; ++mi) std::fprintf(f, "%s%llu", mi ? "," : "", (unsigned long long)B.F[mi]);
        std::fprintf(f, "],\n  \"line_params\": [");
        for (int j = 0; j < E.n_lines; ++j)
            std::fprintf(f, "%s[%llu,%llu]", j ? "," : "", (unsigned long long)B.cfg.x[E.sc.var_line(j, 0)],
                         (unsigned long long)B.cfg.x[E.sc.var_line(j, 1)]);
        std::fprintf(f, "]\n}\n");
        std::fclose(f);
    }
    if (!jsonout.empty()) {
        FILE* f = std::fopen(jsonout.c_str(), "w");
        std::fprintf(f, "{\n  \"witness\": \"%s\",\n  \"K\": %d,\n  \"modulus\": %llu,\n", wpath.c_str(), K, (unsigned long long)zl::g_mod);
        std::fprintf(f, "  \"nvar_cfg\": %d,\n  \"neq_cfg\": %d,\n  \"pivot_variables\": %d,\n  \"gauge_slice_dim\": %d,\n",
                     E.sc.nvar_cfg, E.sc.neq_cfg, nsolve, E.sc.nvar_cfg - nsolve);
        std::fprintf(f, "  \"constant_lift_residual_valuation\": %d,\n", v0);
        std::fprintf(f, "  \"newton_steps\": %zu,\n  \"residual_valuation_history\": [", valhist.size());
        for (size_t i = 0; i < valhist.size(); ++i) std::fprintf(f, "%s%d", i ? "," : "", valhist[i]);
        std::fprintf(f, "],\n  \"stageA_residual_valuation\": %d,\n  \"stageA_reduces_to_witness\": %d,\n", vA, redA ? 1 : 0);
        std::fprintf(f, "  \"frozen_moved\": %d,\n", moved_frozen);
        std::fprintf(f, "  \"sextic_unknowns\": %d,\n  \"sextic_equations_nonzero\": %d,\n  \"sextic_equations_total\": %zu,\n",
                     nf, sextic_nonzero, srows.size());
        std::fprintf(f, "  \"F_reduces_to_witness\": %d,\n  \"condition_matrix_rank_mod13\": %d,\n", redF ? 1 : 0, hz_unit_minor);
        std::fprintf(f, "  \"divisions_ok\": %d,\n  \"mf8_ok\": %d,\n  \"surfaces\": %d,\n", div_ok, mf_ok, E.sc.ns);
        std::fprintf(f, "  \"control_F_fault_nonzero\": %d,\n  \"control_F_fault_division_refused\": %d,\n",
                     ctrl_F_nonzero, ctrl_mf_fail);
        std::fprintf(f, "  \"control_V_fault_valuation\": %d,\n", ctrl_V_val);
        std::fprintf(f, "  \"seconds\": %.2f,\n  \"all_pass\": %d\n}\n", el, ok ? 1 : 0);
        std::fclose(f);
    }
    return ok ? 0 : 1;
}

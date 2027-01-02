// inc_jac.cpp  (Task 1.1)
// The exact incidence scheme Inc of the 14 split (1,1,2) quadric surfaces of the Wave 2i witness and
// its enhancement Inc+ which carries the unique sextic, with their exact Jacobians over F_13 at the
// witness, the gauge directions, the equation selection behind the implication lemma, and controls.
//
// Usage: inc_jac --witness <json> [--json <out>] [--control-witness <json>]
#include "gauge.hpp"
#include "incextract.hpp"

#include <chrono>
#include <cstring>
#include <iostream>

using namespace w2j;
using zl::u64;

static double now_s() {
    using namespace std::chrono;
    return duration_cast<duration<double>>(steady_clock::now().time_since_epoch()).count();
}

struct JacReport {
    int neq = 0, nvar = 0, rank = 0;
};

static JacReport jac_rank(const std::vector<EqRow>& rows, int nvar, std::vector<int>* piv_col = nullptr,
                          std::vector<int>* piv_row = nullptr) {
    JacReport R;
    R.neq = static_cast<int>(rows.size());
    R.nvar = nvar;
    zl::F13Elim E(R.neq, nvar);
    for (int r = 0; r < R.neq; ++r)
        for (auto& [c, v] : rows[r].grad) E.set(r, c, v);
    R.rank = E.eliminate();
    if (piv_col) *piv_col = E.piv_col;
    if (piv_row) *piv_row = E.piv_row;
    return R;
}

// Overlap functionals of surface i on the 49 coefficients of a (6,6) form.
static std::vector<std::vector<int>> overlap_functionals(const Extraction& E, int i) {
    std::vector<std::vector<int>> out;
    const auto& ov = E.ov[i];
    for (size_t k = 0; k < ov.lines.size(); ++k) {
        int fam = ov.lines[k].first;
        Z2 p = ov.line_param[k].s, q = ov.line_param[k].t;
        // powers
        std::array<u64, 7> pp{}, qq{};
        pp[0] = 1; qq[0] = 1;
        for (int e = 1; e <= 6; ++e) { pp[e] = zl::zmul(pp[e - 1], p.a); qq[e] = zl::zmul(qq[e - 1], q.a); }
        for (int t = 0; t <= 6; ++t) {
            std::vector<int> f(49, 0);
            for (int e = 0; e <= 6; ++e) {
                u64 c = zl::zmul(pp[e], qq[6 - e]);
                if (fam == 0) f[e * 7 + t] = static_cast<int>(c % 13);
                else f[t * 7 + e] = static_cast<int>(c % 13);
            }
            out.push_back(std::move(f));
        }
    }
    for (size_t k = 0; k < ov.points.size(); ++k) {
        Z2 s = ov.points[k].first.s, t = ov.points[k].first.t;
        Z2 u = ov.points[k].second.s, v = ov.points[k].second.t;
        std::array<Z2, 7> sp, tp, up, vp;
        sp[0] = Z2(1); tp[0] = Z2(1); up[0] = Z2(1); vp[0] = Z2(1);
        for (int e = 1; e <= 6; ++e) {
            sp[e] = zl::z2mul(sp[e - 1], s); tp[e] = zl::z2mul(tp[e - 1], t);
            up[e] = zl::z2mul(up[e - 1], u); vp[e] = zl::z2mul(vp[e - 1], v);
        }
        std::vector<int> fa(49, 0), fb(49, 0);
        for (int ii = 0; ii <= 6; ++ii)
            for (int jj = 0; jj <= 6; ++jj) {
                Z2 c = zl::z2mul(zl::z2mul(sp[ii], tp[6 - ii]), zl::z2mul(up[jj], vp[6 - jj]));
                fa[ii * 7 + jj] = static_cast<int>(c.a % 13);
                fb[ii * 7 + jj] = static_cast<int>(c.b % 13);
            }
        out.push_back(std::move(fa));
        if (ov.point_deg[k] == 2) out.push_back(std::move(fb));
    }
    return out;
}

int main(int argc, char** argv) {
    std::string wpath, jsonout, ctrlpath;
    int nsurf_limit = 0;
    for (int i = 1; i < argc; ++i) {
        if (!std::strcmp(argv[i], "--witness") && i + 1 < argc) wpath = argv[++i];
        else if (!std::strcmp(argv[i], "--json") && i + 1 < argc) jsonout = argv[++i];
        else if (!std::strcmp(argv[i], "--control-witness") && i + 1 < argc) ctrlpath = argv[++i];
        else if (!std::strcmp(argv[i], "--surfaces") && i + 1 < argc) nsurf_limit = std::atoi(argv[++i]);
    }
    if (wpath.empty()) { std::fprintf(stderr, "need --witness\n"); return 2; }
    zl::set_precision(1);
    double t0 = now_s();
    Witness W = read_witness(wpath);
    if (nsurf_limit > 0 && nsurf_limit < W.ns) { W.V.resize(nsurf_limit); W.ns = nsurf_limit; }
    Extraction E = extract(W);
    IncBuilder B;
    B.sc = E.sc;
    B.cfg = E.cfg;
    B.refresh();

    std::printf("surfaces            %d\n", E.sc.ns);
    std::printf("shared ruling lines %d\n", E.n_lines);
    std::printf("point incidences    %d (total intersection degree %d, conjugate pairs %d)\n",
                E.n_pts_incid, E.n_pt_deg, E.n_conj);
    std::printf("variables  Inc %d   Inc+ %d\n", E.sc.nvar_cfg, E.sc.nvar);
    std::printf("equations  Inc %d   Inc+ %d\n", E.sc.neq_cfg, E.sc.neq);

    // ---- every equation vanishes at the witness -------------------------------------------
    auto rows = B.all_equations();
    int nz = 0;
    for (size_t r = 0; r < rows.size(); ++r) if (rows[r].val % 13) ++nz;
    std::printf("equations nonzero at the witness: %d\n", nz);
    bool ok = (nz == 0);

    // ---- pair classification ----------------------------------------------------------------
    int n_line_pairs = 0, n_deg1 = 0, n_deg2 = 0, n_deg0 = 0;
    for (auto& P : E.pairs) {
        if (P.shared_line) ++n_line_pairs;
        else if (P.deg == 0) ++n_deg0;
        else if (P.deg == 1) ++n_deg1;
        else ++n_deg2;
    }
    std::printf("pairs: shared line %d, degree 2 %d, degree 1 %d, empty %d\n", n_line_pairs, n_deg2, n_deg1, n_deg0);

    // ---- Jacobian of Inc ----------------------------------------------------------------------
    std::vector<EqRow> cfgrows(rows.begin(), rows.begin() + E.sc.neq_cfg);
    std::vector<int> pc_cfg;
    double t1 = now_s();
    JacReport Rc = jac_rank(cfgrows, E.sc.nvar_cfg, &pc_cfg);
    std::printf("rank Jac(Inc)  = %d of %d equations, %d variables  (kernel %d)  [%.1f s]\n",
                Rc.rank, Rc.neq, Rc.nvar, Rc.nvar - Rc.rank, now_s() - t1);

    // ---- Jacobian of Inc+ ----------------------------------------------------------------------
    std::vector<int> pc_all, pr_all;
    t1 = now_s();
    JacReport Ra = jac_rank(rows, E.sc.nvar, &pc_all, &pr_all);
    std::printf("rank Jac(Inc+) = %d of %d equations, %d variables  (kernel %d)  [%.1f s]\n",
                Ra.rank, Ra.neq, Ra.nvar, Ra.nvar - Ra.rank, now_s() - t1);

    // ---- gauge directions ------------------------------------------------------------------------
    auto gv = gauge_directions(E.sc, E.cfg, B.F);
    int bad = 0;
    for (auto& v : gv) {
        for (auto& row : rows) {
            u64 acc = 0;
            for (auto& [c, coef] : row.grad) if (v[c]) acc = (acc + coef % 13 * (v[c] % 13)) % 13;
            if (acc % 13) { ++bad; break; }
        }
    }
    zl::SpanF13 gsp(E.sc.nvar);
    for (auto& v : gv) {
        std::vector<int> iv(E.sc.nvar);
        for (int c = 0; c < E.sc.nvar; ++c) iv[c] = static_cast<int>(v[c] % 13);
        gsp.insert(std::move(iv));
    }
    std::printf("gauge directions %zu, annihilated by Jac(Inc+): %zu, rank %d\n", gv.size(), gv.size() - bad, gsp.rk);
    ok = ok && (bad == 0);

    // restriction of the gauge span to the configuration variables
    zl::SpanF13 gspc(E.sc.nvar_cfg);
    for (auto& v : gv) {
        std::vector<int> iv(E.sc.nvar_cfg);
        for (int c = 0; c < E.sc.nvar_cfg; ++c) iv[c] = static_cast<int>(v[c] % 13);
        gspc.insert(std::move(iv));
    }
    std::printf("gauge rank on configuration variables %d\n", gspc.rk);

    // ---- equation selection behind the implication lemma --------------------------------------
    int total_overlap_rank = 0, total_selected = 0;
    std::vector<std::vector<int>> selected(E.sc.ns);
    bool lemma_ok = true;
    for (int i = 0; i < E.sc.ns; ++i) {
        auto fl = overlap_functionals(E, i);
        zl::SpanF13 sp(49);
        for (auto& f : fl) sp.insert(f);
        int r = sp.rk;
        total_overlap_rank += r;
        // complete to rank 49 with coordinate functionals
        for (int k = 0; k < 49 && sp.rk < 49; ++k) {
            std::vector<int> e(49, 0);
            e[k] = 1;
            if (sp.insert(std::move(e))) selected[i].push_back(k);
        }
        if (sp.rk != 49) lemma_ok = false;
        total_selected += static_cast<int>(selected[i].size());
        std::printf("  surface %2d: lines %zu points %zu -> overlap rank %2d, selected %2zu\n",
                    i, E.ov[i].lines.size(), E.ov[i].points.size(), r, selected[i].size());
    }
    std::printf("total overlap rank %d, total selected sextic equations %d, lemma matrices invertible %d\n",
                total_overlap_rank, total_selected, lemma_ok ? 1 : 0);
    ok = ok && lemma_ok;

    std::vector<EqRow> sel_rows = cfgrows;
    std::vector<int> sel_eq_index;
    for (int k = 0; k < E.sc.neq_cfg; ++k) sel_eq_index.push_back(k);
    for (int i = 0; i < E.sc.ns; ++i)
        for (int k : selected[i]) { sel_rows.push_back(rows[E.sc.eq_F(i, k)]); sel_eq_index.push_back(E.sc.eq_F(i, k)); }
    std::vector<int> pc_sel;
    t1 = now_s();
    JacReport Rs = jac_rank(sel_rows, E.sc.nvar, &pc_sel);
    std::printf("rank Jac(selected) = %d of %d equations  (expected full row rank)  [%.1f s]\n",
                Rs.rank, Rs.neq, now_s() - t1);
    bool sel_full = (Rs.rank == Rs.neq);
    ok = ok && sel_full;

    // ---- control 1: a non-gauge perturbation breaks the equations ------------------------------
    int ctrl1_broken = 0;
    {
        IncBuilder Bp = B;
        int v = pc_sel.empty() ? 0 : pc_sel[0];
        Bp.cfg.x[v] = zl::zadd(Bp.cfg.x[v], 1);
        Bp.refresh();
        auto rr = Bp.all_equations();
        for (auto& r : rr) if (r.val % 13) ++ctrl1_broken;
    }
    std::printf("control, witness perturbed in one pivot variable: %d equations nonzero\n", ctrl1_broken);

    // ---- control 2: a corrupted Jacobian entry breaks the gauge identity -----------------------
    int ctrl2_bad = 0;
    {
        auto rr = rows;
        for (auto& r : rr) if (!r.grad.empty()) { r.grad[0].second = zl::zadd(r.grad[0].second, 1); break; }
        for (auto& v : gv) {
            for (auto& row : rr) {
                u64 acc = 0;
                for (auto& [c, coef] : row.grad) if (v[c]) acc = (acc + coef % 13 * (v[c] % 13)) % 13;
                if (acc % 13) { ++ctrl2_bad; break; }
            }
        }
    }
    std::printf("control, one corrupted Jacobian entry: %d of %zu gauge directions no longer annihilated\n",
                ctrl2_bad, gv.size());

    // ---- control 3: dropping one genuine incidence destroys rigidity -----------------------------
    int ctrl_drop_line_kernel = -1, ctrl_drop_point_kernel = -1;
    {
        IncScheme sc2 = E.sc;
        sc2.lines.erase(sc2.lines.begin());
        IncBuilder B2; B2.sc = sc2; B2.cfg = E.cfg; B2.refresh();
        // recompute the equation layout offsets after the removal
        sc2.pt_base.clear(); sc2.pt_eq_base.clear();
        int base = 24 * sc2.ns + 2 * static_cast<int>(sc2.lines.size());
        int ebase = 0;
        for (size_t m = 0; m < sc2.pts.size(); ++m) { sc2.pt_base.push_back(base); base += 4 * sc2.pts[m].e; sc2.pt_eq_base.push_back(ebase); ebase += 5 * sc2.pts[m].e; }
        sc2.nvar_cfg = base;
        sc2.neq_cfg = 8 * static_cast<int>(sc2.lines.size()) + ebase;
        for (int mi = 0; mi < 462; ++mi) if (sc2.fvar_of_mon[mi] >= 0) sc2.fvar_of_mon[mi] = sc2.nvar_cfg + (sc2.fvar_of_mon[mi] - E.sc.nvar_cfg);
        sc2.nvar = sc2.nvar_cfg + 461;
        B2.sc = sc2;
        B2.cfg.x.assign(sc2.nvar, 0);
        for (int i = 0; i < sc2.ns; ++i) for (int r = 0; r < 4; ++r) for (int c = 0; c < 6; ++c) B2.cfg.x[sc2.var_V(i, r, c)] = E.cfg.x[E.sc.var_V(i, r, c)];
        for (size_t j = 0; j < sc2.lines.size(); ++j) { B2.cfg.x[sc2.var_line(static_cast<int>(j), 0)] = E.cfg.x[E.sc.var_line(static_cast<int>(j) + 1, 0)]; B2.cfg.x[sc2.var_line(static_cast<int>(j), 1)] = E.cfg.x[E.sc.var_line(static_cast<int>(j) + 1, 1)]; }
        for (size_t m = 0; m < sc2.pts.size(); ++m) for (int q = 0; q < 4; ++q) for (int comp = 0; comp < sc2.pts[m].e; ++comp)
            B2.cfg.x[sc2.var_pt(static_cast<int>(m), q, comp)] = E.cfg.x[E.sc.var_pt(static_cast<int>(m), q, comp)];
        for (int mi = 0; mi < 462; ++mi) if (sc2.fvar_of_mon[mi] >= 0) B2.cfg.x[sc2.fvar_of_mon[mi]] = E.cfg.x[E.sc.fvar_of_mon[mi]];
        B2.refresh();
        auto r2 = B2.cfg_equations();
        JacReport RR = jac_rank(r2, sc2.nvar_cfg);
        ctrl_drop_line_kernel = RR.nvar - RR.rank;
        std::printf("control, one shared line dropped from Inc: %d equations, %d variables, kernel %d (gauge is 133)\n",
                    RR.neq, RR.nvar, ctrl_drop_line_kernel);
    }
    {
        IncScheme sc2 = E.sc;
        int e0 = sc2.pts[0].e;
        sc2.pts.erase(sc2.pts.begin());
        sc2.pt_base.clear(); sc2.pt_eq_base.clear();
        int base = 24 * sc2.ns + 2 * static_cast<int>(sc2.lines.size());
        int ebase = 0;
        for (size_t m = 0; m < sc2.pts.size(); ++m) { sc2.pt_base.push_back(base); base += 4 * sc2.pts[m].e; sc2.pt_eq_base.push_back(ebase); ebase += 5 * sc2.pts[m].e; }
        sc2.nvar_cfg = base;
        sc2.neq_cfg = 8 * static_cast<int>(sc2.lines.size()) + ebase;
        for (int mi = 0; mi < 462; ++mi) if (sc2.fvar_of_mon[mi] >= 0) sc2.fvar_of_mon[mi] = sc2.nvar_cfg + (sc2.fvar_of_mon[mi] - E.sc.nvar_cfg);
        sc2.nvar = sc2.nvar_cfg + 461;
        IncBuilder B2; B2.sc = sc2;
        B2.cfg.x.assign(sc2.nvar, 0);
        for (int i = 0; i < sc2.ns; ++i) for (int r = 0; r < 4; ++r) for (int c = 0; c < 6; ++c) B2.cfg.x[sc2.var_V(i, r, c)] = E.cfg.x[E.sc.var_V(i, r, c)];
        for (size_t j = 0; j < sc2.lines.size(); ++j) { B2.cfg.x[sc2.var_line(static_cast<int>(j), 0)] = E.cfg.x[E.sc.var_line(static_cast<int>(j), 0)]; B2.cfg.x[sc2.var_line(static_cast<int>(j), 1)] = E.cfg.x[E.sc.var_line(static_cast<int>(j), 1)]; }
        for (size_t m = 0; m < sc2.pts.size(); ++m) for (int q = 0; q < 4; ++q) for (int comp = 0; comp < sc2.pts[m].e; ++comp)
            B2.cfg.x[sc2.var_pt(static_cast<int>(m), q, comp)] = E.cfg.x[E.sc.var_pt(static_cast<int>(m) + 1, q, comp)];
        for (int mi = 0; mi < 462; ++mi) if (sc2.fvar_of_mon[mi] >= 0) B2.cfg.x[sc2.fvar_of_mon[mi]] = E.cfg.x[E.sc.fvar_of_mon[mi]];
        B2.refresh();
        auto r2 = B2.cfg_equations();
        JacReport RR = jac_rank(r2, sc2.nvar_cfg);
        ctrl_drop_point_kernel = RR.nvar - RR.rank;
        std::printf("control, one intersection point (degree %d) dropped from Inc: %d equations, %d variables, kernel %d (gauge is 133)\n",
                    e0, RR.neq, RR.nvar, ctrl_drop_point_kernel);
    }

    // ---- control 4: a different witness -----------------------------------------------------------
    int ctrl3_rank = -1, ctrl3_nvar = -1, ctrl3_neq = -1, ctrl3_lines = -1, ctrl3_ptdeg = -1;
    if (!ctrlpath.empty()) {
        try {
            Witness W2 = read_witness(ctrlpath);
            Extraction E2 = extract(W2);
            IncBuilder B2; B2.sc = E2.sc; B2.cfg = E2.cfg; B2.refresh();
            auto r2 = B2.all_equations();
            int nz2 = 0;
            for (auto& r : r2) if (r.val % 13) ++nz2;
            JacReport R2 = jac_rank(r2, E2.sc.nvar);
            ctrl3_rank = R2.rank; ctrl3_nvar = R2.nvar; ctrl3_neq = R2.neq;
            ctrl3_lines = E2.n_lines; ctrl3_ptdeg = E2.n_pt_deg;
            std::printf("control witness %s: %d surfaces, %d lines, intersection degree %d, equations nonzero %d, "
                        "rank Jac(Inc+) %d of %d, kernel %d\n",
                        ctrlpath.c_str(), E2.sc.ns, E2.n_lines, E2.n_pt_deg, nz2, R2.rank, R2.neq, R2.nvar - R2.rank);
        } catch (const std::exception& ex) {
            std::printf("control witness %s: extraction refused (%s)\n", ctrlpath.c_str(), ex.what());
        }
    }

    double el = now_s() - t0;
    std::printf("all checks pass: %d   [%.1f s]\n", ok ? 1 : 0, el);

    if (!jsonout.empty()) {
        FILE* f = std::fopen(jsonout.c_str(), "w");
        std::fprintf(f, "{\n");
        std::fprintf(f, "  \"witness\": \"%s\",\n", wpath.c_str());
        std::fprintf(f, "  \"surfaces\": %d,\n", E.sc.ns);
        std::fprintf(f, "  \"shared_lines\": %d,\n", E.n_lines);
        std::fprintf(f, "  \"point_incidences\": %d,\n", E.n_pts_incid);
        std::fprintf(f, "  \"intersection_degree\": %d,\n", E.n_pt_deg);
        std::fprintf(f, "  \"conjugate_pairs\": %d,\n", E.n_conj);
        std::fprintf(f, "  \"pairs_shared_line\": %d,\n", n_line_pairs);
        std::fprintf(f, "  \"pairs_degree2\": %d,\n", n_deg2);
        std::fprintf(f, "  \"pairs_degree1\": %d,\n", n_deg1);
        std::fprintf(f, "  \"pairs_empty\": %d,\n", n_deg0);
        std::fprintf(f, "  \"nvar_inc\": %d,\n  \"neq_inc\": %d,\n  \"rank_inc\": %d,\n", E.sc.nvar_cfg, E.sc.neq_cfg, Rc.rank);
        std::fprintf(f, "  \"nvar_incplus\": %d,\n  \"neq_incplus\": %d,\n  \"rank_incplus\": %d,\n", E.sc.nvar, E.sc.neq, Ra.rank);
        std::fprintf(f, "  \"kernel_incplus\": %d,\n", E.sc.nvar - Ra.rank);
        std::fprintf(f, "  \"gauge_count\": %zu,\n  \"gauge_rank\": %d,\n  \"gauge_rank_cfg\": %d,\n  \"gauge_annihilated\": %d,\n",
                     gv.size(), gsp.rk, gspc.rk, bad == 0 ? 1 : 0);
        std::fprintf(f, "  \"total_overlap_rank\": %d,\n  \"selected_sextic_equations\": %d,\n", total_overlap_rank, total_selected);
        std::fprintf(f, "  \"selected_total\": %d,\n  \"rank_selected\": %d,\n  \"selected_full_row_rank\": %d,\n",
                     Rs.neq, Rs.rank, sel_full ? 1 : 0);
        std::fprintf(f, "  \"lemma_matrices_invertible\": %d,\n", lemma_ok ? 1 : 0);
        std::fprintf(f, "  \"equations_nonzero_at_witness\": %d,\n", nz);
        std::fprintf(f, "  \"control_perturb_broken\": %d,\n", ctrl1_broken);
        std::fprintf(f, "  \"control_corrupt_gauge_fail\": %d,\n", ctrl2_bad);
        std::fprintf(f, "  \"control_drop_line_kernel\": %d,\n  \"control_drop_point_kernel\": %d,\n",
                     ctrl_drop_line_kernel, ctrl_drop_point_kernel);
        std::fprintf(f, "  \"control_witness_path\": \"%s\",\n", ctrlpath.c_str());
        std::fprintf(f, "  \"control_witness_lines\": %d,\n  \"control_witness_intersection_degree\": %d,\n",
                     ctrl3_lines, ctrl3_ptdeg);
        std::fprintf(f, "  \"control_witness_rank\": %d,\n  \"control_witness_neq\": %d,\n  \"control_witness_nvar\": %d,\n",
                     ctrl3_rank, ctrl3_neq, ctrl3_nvar);
        std::fprintf(f, "  \"pivot_columns_selected\": [");
        for (size_t i = 0; i < pc_sel.size(); ++i) std::fprintf(f, "%s%d", i ? "," : "", pc_sel[i]);
        std::fprintf(f, "],\n");
        std::fprintf(f, "  \"seconds\": %.2f,\n  \"all_pass\": %d\n}\n", el, ok ? 1 : 0);
        std::fclose(f);
    }
    return ok ? 0 : 1;
}

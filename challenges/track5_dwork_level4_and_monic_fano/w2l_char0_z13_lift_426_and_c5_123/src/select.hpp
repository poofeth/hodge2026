// select.hpp
// The per surface overlap functionals on H^0(O_{S_i}(6)) (the 49 coefficients of a (6,6) form) with
// respect to the strictly earlier surfaces, and the selection of a complementary set of coefficient
// equations. The implication lemma says: if the 49 x 49 matrix [overlaps ; selected] is invertible
// and F vanishes on S_1, ..., S_{i-1}, then the selected equations alone force F|_{S_i} = 0.
#pragma once

#include "incextract.hpp"

namespace w2j {

inline std::vector<std::vector<int>> overlap_functionals(const Extraction& E, int i) {
    std::vector<std::vector<int>> out;
    const auto& ov = E.ov[i];
    for (size_t k = 0; k < ov.lines.size(); ++k) {
        int fam = ov.lines[k].first;
        Z2 p = ov.line_param[k].s, q = ov.line_param[k].t;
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

struct Selection {
    std::vector<std::vector<int>> selected;      // per surface, the chosen coefficient positions
    std::vector<int> overlap_rank;
    int total_overlap_rank = 0;
    int total_selected = 0;
    bool lemma_ok = true;
};

inline Selection select_equations(const Extraction& E) {
    Selection S;
    S.selected.assign(E.sc.ns, {});
    S.overlap_rank.assign(E.sc.ns, 0);
    for (int i = 0; i < E.sc.ns; ++i) {
        auto fl = overlap_functionals(E, i);
        zl::SpanF13 sp(49);
        for (auto& f : fl) sp.insert(f);
        S.overlap_rank[i] = sp.rk;
        S.total_overlap_rank += sp.rk;
        for (int k = 0; k < 49 && sp.rk < 49; ++k) {
            std::vector<int> e(49, 0);
            e[k] = 1;
            if (sp.insert(std::move(e))) S.selected[i].push_back(k);
        }
        if (sp.rk != 49) S.lemma_ok = false;
        S.total_selected += static_cast<int>(S.selected[i].size());
    }
    return S;
}

}  // namespace w2j

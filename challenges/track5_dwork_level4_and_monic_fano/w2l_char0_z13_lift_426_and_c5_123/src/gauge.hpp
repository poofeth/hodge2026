// gauge.hpp
// The gauge directions of Inc+ at a point: the 36 generators of gl_6 acting on P^5 (the scalar one
// acts trivially on the configuration, so the image is the 35-dimensional Lie algebra of PGL_6) and,
// for each of the 14 surfaces, the 8 generators of gl_2 + gl_2 reparametrising the Segre quadric
// (one combination of which acts trivially on the parameters, so each surface contributes 7).
// Expected total rank 14*7 + 36 - 1 = 133.
#pragma once

#include "incdata.hpp"

namespace w2j {

// x_b * dF/dx_a as a sextic.
inline std::array<u64, 462> shift_deriv(const std::array<u64, 462>& F, int a, int b) {
    std::array<u64, 462> out{};
    const auto& M6 = mons()[6];
    for (int mi = 0; mi < 462; ++mi) {
        u64 f = F[mi];
        if (!f || M6[mi][a] == 0) continue;
        Mon m = M6[mi];
        u64 coef = zl::zmul(f, zl::zfrom(m[a]));
        m[a] -= 1; m[b] += 1;
        int id = mon_index(m);
        out[id] = zl::zadd(out[id], coef);
    }
    return out;
}

// One gauge direction as a dense vector of length nvar.
using GaugeVec = std::vector<u64>;

inline std::vector<GaugeVec> gauge_directions(const IncScheme& sc, const Config& cfg, const std::array<u64, 462>& F) {
    std::vector<GaugeVec> out;
    // ---- gl_6 ---------------------------------------------------------------------------
    for (int a = 0; a < 6; ++a)
        for (int b = 0; b < 6; ++b) {
            GaugeVec v(sc.nvar, 0);
            for (int i = 0; i < sc.ns; ++i)
                for (int r = 0; r < 4; ++r) v[sc.var_V(i, r, a)] = cfg.x[sc.var_V(i, r, b)];
            auto dF = shift_deriv(F, a, b);
            u64 lam = dF[sc.m0];            // cancel the motion of the normalised coefficient
            for (int mi = 0; mi < 462; ++mi) {
                if (mi == sc.m0) continue;
                u64 val = zl::zsub(zl::zmul(lam, F[mi]), dF[mi]);
                v[sc.fvar_of_mon[mi]] = val;
            }
            out.push_back(std::move(v));
        }
    // ---- per surface Segre reparametrisation -----------------------------------------------
    // side 0: g' acts on (s,t); side 1: h' acts on (u,v).
    for (int i = 0; i < sc.ns; ++i)
        for (int side = 0; side < 2; ++side)
            for (int a0 = 0; a0 < 2; ++a0)
                for (int a1 = 0; a1 < 2; ++a1) {
                    GaugeVec v(sc.nvar, 0);
                    // delta V
                    for (int al = 0; al < 2; ++al)
                        for (int be = 0; be < 2; ++be) {
                            int r = 2 * al + be;
                            int rp = -1;
                            if (side == 0) { if (al != a0) continue; rp = 2 * a1 + be; }
                            else { if (be != a0) continue; rp = 2 * al + a1; }
                            for (int c = 0; c < 6; ++c)
                                v[sc.var_V(i, r, c)] = zl::zsub(v[sc.var_V(i, r, c)], cfg.x[sc.var_V(i, rp, c)]);
                        }
                    // delta of the chart coordinates
                    auto dchart = [&](int chart, Z2 w) -> Z2 {
                        // chart 0: (s,t) = (w,1); chart 1: (s,t) = (1,w)
                        Z2 w2 = zl::z2mul(w, w);
                        if (chart == 0) {
                            if (a0 == 0 && a1 == 0) return w;                 // w * g00
                            if (a0 == 1 && a1 == 0) return Z2(1);             // g10
                            if (a0 == 0 && a1 == 1) return zl::z2neg(w2);     // -w^2 g01
                            return zl::z2neg(w);                              // -w g11
                        } else {
                            if (a0 == 0 && a1 == 1) return Z2(1);             // g01
                            if (a0 == 1 && a1 == 1) return w;                 // w g11
                            if (a0 == 0 && a1 == 0) return zl::z2neg(w);      // -w g00
                            return zl::z2neg(w2);                             // -w^2 g10
                        }
                    };
                    for (size_t j = 0; j < sc.lines.size(); ++j) {
                        const LineInc& li = sc.lines[j];
                        for (int sd = 0; sd < 2; ++sd) {
                            int si = sd == 0 ? li.a : li.b;
                            int fam = sd == 0 ? li.fa : li.fb;
                            int ch = sd == 0 ? li.chart_a : li.chart_b;
                            if (si != i) continue;
                            if (fam != side) continue;   // family 0 uses (s,t), family 1 uses (u,v)
                            int var = sc.var_line(static_cast<int>(j), sd);
                            Z2 d = dchart(ch, Z2(cfg.x[var]));
                            v[var] = zl::zadd(v[var], d.a);
                        }
                    }
                    for (size_t m = 0; m < sc.pts.size(); ++m) {
                        const PtInc& pi = sc.pts[m];
                        for (int sd = 0; sd < 2; ++sd) {
                            int si = sd == 0 ? pi.a : pi.b;
                            if (si != i) continue;
                            int which = 2 * sd + side;            // 0:(s:t)_a 1:(u:v)_a 2:(s:t)_b 3:(u:v)_b
                            int ch = pi.ch[which];
                            int var = sc.var_pt(static_cast<int>(m), which, 0);
                            Z2 w(cfg.x[var], pi.e == 2 ? cfg.x[var + 1] : 0);
                            Z2 d = dchart(ch, w);
                            v[var] = zl::zadd(v[var], d.a);
                            if (pi.e == 2) v[var + 1] = zl::zadd(v[var + 1], d.b);
                        }
                    }
                    out.push_back(std::move(v));
                }
    return out;
}

}  // namespace w2j

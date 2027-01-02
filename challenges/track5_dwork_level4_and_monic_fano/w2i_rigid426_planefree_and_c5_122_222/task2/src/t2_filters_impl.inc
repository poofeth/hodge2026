// t2_filters.cpp -- implementation, see t2_filters.hpp
#include "t2_filters.hpp"

namespace t2 {

AmbWeightBasis ambient_weight_basis() {
    AmbWeightBasis A;
    const MonTab& T = MT(6, 2);
    std::vector<int> vw(amb_wt().begin(), amb_wt().end());
    for (int i = 0; i < T.size(); ++i) A.mon[mon_weight(T.mons[i], vw, 6)].push_back(i);
    for (int w = 0; w < 5; ++w) A.dim[w] = int(A.mon[w].size());
    return A;
}

Sub make_sub(const std::string& name, const std::vector<std::array<int, 6>>& bas,
             const std::vector<int>& wt) {
    Sub S;
    S.name = name;
    S.nv = int(bas.size());
    S.basis = bas;
    S.wt = wt;
    return S;
}

std::vector<Dense> rows_to_forms(const std::vector<std::vector<int>>& rows, int w,
                                 const AmbWeightBasis& awb) {
    std::vector<Dense> out;
    for (const auto& r : rows) {
        Dense f(MT(6, 2).size(), 0);
        for (int j = 0; j < awb.dim[w]; ++j) f[awb.mon[w][j]] = r[j];
        out.push_back(std::move(f));
    }
    return out;
}

// row reduce (rows x cols, row major) in place; returns the rank, fills pivots
static int rref(std::vector<int>& M, int nr, int nc, int p, std::vector<int>& pivots) {
    pivots.clear();
    int rk = 0;
    for (int c = 0; c < nc && rk < nr; ++c) {
        int piv = -1;
        for (int r = rk; r < nr; ++r)
            if (M[size_t(r) * nc + c]) { piv = r; break; }
        if (piv < 0) continue;
        if (piv != rk)
            for (int j = 0; j < nc; ++j) std::swap(M[size_t(rk) * nc + j], M[size_t(piv) * nc + j]);
        int iv = invm(M[size_t(rk) * nc + c], p);
        for (int j = c; j < nc; ++j) M[size_t(rk) * nc + j] = mulm(M[size_t(rk) * nc + j], iv, p);
        for (int r = 0; r < nr; ++r) {
            if (r == rk) continue;
            int f = M[size_t(r) * nc + c];
            if (!f) continue;
            for (int j = c; j < nc; ++j)
                M[size_t(r) * nc + j] =
                    subm(M[size_t(r) * nc + j], mulm(f, M[size_t(rk) * nc + j], p), p);
        }
        pivots.push_back(c);
        ++rk;
    }
    return rk;
}

// express the rows of (nr x n) M in terms of the RREF basis B (nb x n with pivots
// bpiv); returns false if some row is not in the span
static bool coords_in_basis(const std::vector<int>& M, int nr, int n,
                            const std::vector<Dense>& B, const std::vector<int>& bpiv, int p,
                            std::vector<int>& out) {
    int nb = int(B.size());
    out.assign(size_t(std::max(nr, 0)) * std::max(nb, 1), 0);
    for (int r = 0; r < nr; ++r) {
        std::vector<int> v(n);
        for (int c = 0; c < n; ++c) v[c] = M[size_t(r) * n + c];
        for (int t = 0; t < nb; ++t) {
            int f = v[bpiv[t]];
            if (!f) continue;
            out[size_t(r) * nb + t] = f;
            for (int c = 0; c < n; ++c) v[c] = subm(v[c], mulm(f, B[t][c], p), p);
        }
        for (int c = 0; c < n; ++c)
            if (v[c]) return false;
    }
    return true;
}

Filter compile_filter(const std::string& name, const Sub& S, const CoreSet& cores,
                      const AmbWeightBasis& awb, int p) {
    Filter F;
    F.name = name;
    F.S = S;
    F.dimS = S.nv;
    int nmon = MT(S.nv, 2).size();
    for (int w = 0; w < 5; ++w) {
        std::vector<Dense> imgs;
        for (int j = 0; j < awb.dim[w]; ++j) {
            Dense m(MT(6, 2).size(), 0);
            m[awb.mon[w][j]] = 1 % p;
            imgs.push_back(restrict_form(m, 2, S, p));
        }
        std::vector<int> M(size_t(imgs.size()) * nmon, 0);
        for (size_t r = 0; r < imgs.size(); ++r)
            for (int c = 0; c < nmon; ++c) M[r * nmon + c] = imgs[r][c];
        std::vector<int> piv;
        int rk = rref(M, int(imgs.size()), nmon, p, piv);
        F.imdim[w] = rk;
        for (int r = 0; r < rk; ++r) {
            Dense b(nmon, 0);
            for (int c = 0; c < nmon; ++c) b[c] = M[size_t(r) * nmon + c];
            F.imb[w].push_back(std::move(b));
        }
        F.hascore[w] = false;
        if (!cores[w].present || rk == 0 || cores[w].dim == 0) continue;
        // coordinates of the ambient weight-w monomials in the Im_w(S) basis
        std::vector<int> Mi(size_t(awb.dim[w]) * nmon, 0);
        for (int j = 0; j < awb.dim[w]; ++j)
            for (int c = 0; c < nmon; ++c) Mi[size_t(j) * nmon + c] = imgs[j][c];
        std::vector<int> amb_in_im;
        if (!coords_in_basis(Mi, awb.dim[w], nmon, F.imb[w], piv, p, amb_in_im)) continue;
        // coordinates of the ambient weight-w monomials in the core basis
        int cn = MT(cores[w].sub.nv, 2).size();
        std::vector<int> cpiv;
        {
            std::vector<int> CB(size_t(cores[w].dim) * cn, 0);
            for (int r = 0; r < cores[w].dim; ++r)
                for (int c = 0; c < cn; ++c) CB[size_t(r) * cn + c] = cores[w].basis[r][c];
            int crk = rref(CB, cores[w].dim, cn, p, cpiv);
            if (crk != cores[w].dim) continue;
        }
        std::vector<int> Mc(size_t(awb.dim[w]) * cn, 0);
        for (int j = 0; j < awb.dim[w]; ++j) {
            Dense m(MT(6, 2).size(), 0);
            m[awb.mon[w][j]] = 1 % p;
            Dense rj = restrict_form(m, 2, cores[w].sub, p);
            for (int c = 0; c < cn; ++c) Mc[size_t(j) * cn + c] = rj[c];
        }
        std::vector<int> amb_in_core;
        if (!coords_in_basis(Mc, awb.dim[w], cn, cores[w].basis, cpiv, p, amb_in_core)) continue;
        // solve amb_in_core = amb_in_im * pi
        int cd = cores[w].dim;
        std::vector<int> A(size_t(awb.dim[w]) * (rk + cd), 0);
        for (int j = 0; j < awb.dim[w]; ++j) {
            for (int r = 0; r < rk; ++r) A[size_t(j) * (rk + cd) + r] = amb_in_im[size_t(j) * rk + r];
            for (int r = 0; r < cd; ++r)
                A[size_t(j) * (rk + cd) + rk + r] = amb_in_core[size_t(j) * cd + r];
        }
        std::vector<int> apiv;
        rref(A, awb.dim[w], rk + cd, p, apiv);
        std::vector<int> pim(size_t(rk) * cd, 0);
        bool good = true;
        for (int r = 0; r < rk; ++r) {
            int found = -1;
            for (int t = 0; t < int(apiv.size()); ++t)
                if (apiv[t] == r) { found = t; break; }
            if (found < 0) { good = false; break; }
            for (int c = 0; c < cd; ++c) pim[size_t(r) * cd + c] = A[size_t(found) * (rk + cd) + rk + c];
        }
        if (!good) continue;
        F.hascore[w] = true;
        F.pi[w] = pim;
    }
    return F;
}

// all e-dimensional subspaces of the row space of Zb (nz x n, row major)
static void enum_sub_of(const std::vector<int>& Zb, int nz, int n, int e, int p,
                        std::vector<std::vector<int>>& out) {
    out.clear();
    if (e > nz) return;
    std::vector<std::vector<int>> G;
    enum_grassmannian(e, nz, p, G);
    out.reserve(G.size());
    for (const auto& g : G) {
        std::vector<int> M(size_t(e) * n, 0);
        for (int r = 0; r < e; ++r)
            for (int t = 0; t < nz; ++t) {
                int f = g[size_t(r) * nz + t];
                if (!f) continue;
                for (int c = 0; c < n; ++c)
                    M[size_t(r) * n + c] =
                        addm(M[size_t(r) * n + c], mulm(f, Zb[size_t(t) * n + c], p), p);
            }
        out.push_back(std::move(M));
    }
}

// preimage in Im_w(S) of the core subspace U (eu x cd, row major)
static std::vector<int> core_preimage(const Filter& F, int w, const std::vector<int>& U, int eu,
                                      int cd, int p, int& nz) {
    int rk = F.imdim[w];
    if (!F.hascore[w]) {
        std::vector<int> Z(size_t(rk) * rk, 0);
        for (int i = 0; i < rk; ++i) Z[size_t(i) * rk + i] = 1 % p;
        nz = rk;
        return Z;
    }
    std::vector<int> Ur = U;
    std::vector<int> upiv;
    int urk = eu ? rref(Ur, eu, cd, p, upiv) : 0;
    std::vector<char> ispiv(cd, 0);
    for (int c : upiv) ispiv[c] = 1;
    std::vector<int> frees;
    for (int c = 0; c < cd; ++c)
        if (!ispiv[c]) frees.push_back(c);
    int nq = int(frees.size());
    std::vector<int> Mtx(size_t(rk) * std::max(nq, 1), 0);
    for (int i = 0; i < rk; ++i)
        for (int q = 0; q < nq; ++q) {
            int c = frees[q];
            int val = F.pi[w][size_t(i) * cd + c];
            for (int r = 0; r < urk; ++r)
                val = subm(val, mulm(F.pi[w][size_t(i) * cd + upiv[r]], Ur[size_t(r) * cd + c], p), p);
            Mtx[size_t(i) * nq + q] = val;
        }
    std::vector<int> Tm(size_t(std::max(nq, 1)) * rk, 0);
    for (int i = 0; i < rk; ++i)
        for (int q = 0; q < nq; ++q) Tm[size_t(q) * rk + i] = Mtx[size_t(i) * nq + q];
    std::vector<int> tpiv;
    int trk = nq ? rref(Tm, nq, rk, p, tpiv) : 0;
    std::vector<char> tp(rk, 0);
    for (int c : tpiv) tp[c] = 1;
    std::vector<int> tfree;
    for (int c = 0; c < rk; ++c)
        if (!tp[c]) tfree.push_back(c);
    nz = int(tfree.size());
    std::vector<int> Z(size_t(std::max(nz, 1)) * rk, 0);
    for (int i = 0; i < nz; ++i) {
        Z[size_t(i) * rk + tfree[i]] = 1 % p;
        for (int r = 0; r < trk; ++r)
            Z[size_t(i) * rk + tpiv[r]] = subm(0, Tm[size_t(r) * rk + tfree[i]], p);
    }
    return Z;
}

ChainResult run_chain(const std::vector<Dense>& Gs_cache, const std::vector<Filter>& filters,
                      const CoreSet& cores, const AmbWeightBasis& awb, const std::array<int, 5>& d,
                      const PartialV& init, int p, long long node_cap, int first_filter,
                      int last_filter) {
    ChainResult R;
    for (int w = 0; w < 5; ++w) {
        if (init.fixed[w]) { R.allowed[w].assign(1, std::vector<int>()); continue; }
        if (!cores[w].present || cores[w].dim == 0) {
            R.allowed[w].assign(1, std::vector<int>());
            continue;
        }
        std::vector<std::vector<int>> Gg;
        enum_grassmannian(std::min(d[w], cores[w].dim), cores[w].dim, p, Gg);
        R.allowed[w] = Gg;
    }

    if (last_filter < 0 || last_filter >= int(filters.size())) last_filter = int(filters.size()) - 1;
    for (int fi = first_filter; fi <= last_filter; ++fi) {
        const Filter& F = filters[fi];
        const Dense& Gs = Gs_cache[fi];
        std::array<std::vector<std::pair<int, std::vector<int>>>, 5> cand;  // (allowed index, U)
        long long est = 1;
        bool empty_cand = false, over = false;
        for (int w = 0; w < 5 && !over; ++w) {
            int rk = F.imdim[w];
            if (init.fixed[w]) {
                std::vector<Dense> forms = rows_to_forms(init.rows[w], w, awb);
                int nmon = MT(F.S.nv, 2).size();
                std::vector<int> M;
                int nr = 0;
                for (const auto& f : forms) {
                    Dense rf = restrict_form(f, 2, F.S, p);
                    M.insert(M.end(), rf.begin(), rf.end());
                    ++nr;
                }
                std::vector<int> pv;
                int rr = nr ? rref(M, nr, nmon, p, pv) : 0;
                if (rr == 0 || rk == 0) { cand[w].push_back({0, std::vector<int>()}); continue; }
                std::vector<int> pivim;
                for (int t = 0; t < rk; ++t) {
                    int pc = -1;
                    for (int c = 0; c < nmon; ++c)
                        if (F.imb[w][t][c]) { pc = c; break; }
                    pivim.push_back(pc);
                }
                std::vector<int> U;
                if (!coords_in_basis(M, rr, nmon, F.imb[w], pivim, p, U)) { empty_cand = true; break; }
                cand[w].push_back({0, U});
                continue;
            }
            int e = std::min(d[w], rk);
            if (e == 0 || rk == 0) { cand[w].push_back({0, std::vector<int>()}); continue; }
            int cd = cores[w].present ? cores[w].dim : 0;
            int nal = F.hascore[w] ? int(R.allowed[w].size()) : 1;
            for (int ai = 0; ai < nal; ++ai) {
                const std::vector<int>& U = R.allowed[w][ai];
                int eu = cd ? int(U.size() / std::max(cd, 1)) : 0;
                int nz = 0;
                std::vector<int> Z = core_preimage(F, w, U, eu, cd, p, nz);
                std::vector<std::vector<int>> subs;
                enum_sub_of(Z, nz, rk, e, p, subs);
                for (auto& s : subs) cand[w].push_back({ai, std::move(s)});
            }
            if (cand[w].empty()) { empty_cand = true; break; }
            est *= (long long)cand[w].size();
            if (est > node_cap) over = true;
        }
        if (empty_cand) {
            R.dead = true;
            R.dead_at = F.name + "(no-candidate)";
            return R;
        }
        if (over) { R.skipped.push_back(F.name); continue; }

        std::array<int, 5> ix{};
        std::array<std::vector<int>, 5> pass_ai;
        bool any = false;
        std::vector<int> vwS(F.S.wt.begin(), F.S.wt.end());
        while (true) {
            std::vector<Dense> gens;
            std::vector<int> gw, gd;
            for (int w = 0; w < 5; ++w) {
                const std::vector<int>& U = cand[w][ix[w]].second;
                int rk = F.imdim[w];
                int e = rk ? int(U.size() / rk) : 0;
                for (int r = 0; r < e; ++r) {
                    Dense f(MT(F.S.nv, 2).size(), 0);
                    for (int t = 0; t < rk; ++t) {
                        int c = U[size_t(r) * rk + t];
                        if (!c) continue;
                        for (size_t q = 0; q < f.size(); ++q)
                            f[q] = addm(f[q], mulm(c, F.imb[w][t][q], p), p);
                    }
                    if (!is_zero(f)) { gens.push_back(std::move(f)); gw.push_back(w); gd.push_back(2); }
                }
            }
            ++R.nodes;
            if (graded_member(Gs, gens, gw, gd, F.S.nv, vwS, p, nullptr)) {
                any = true;
                for (int w = 0; w < 5; ++w)
                    if (!init.fixed[w] && F.hascore[w]) pass_ai[w].push_back(cand[w][ix[w]].first);
            }
            int w = 0;
            while (w < 5) {
                if (++ix[w] < int(cand[w].size())) break;
                ix[w] = 0;
                ++w;
            }
            if (w == 5) break;
        }
        if (!any) {
            R.dead = true;
            R.dead_at = F.name;
            return R;
        }
        for (int w = 0; w < 5; ++w) {
            if (init.fixed[w] || !F.hascore[w] || pass_ai[w].empty()) continue;
            std::sort(pass_ai[w].begin(), pass_ai[w].end());
            pass_ai[w].erase(std::unique(pass_ai[w].begin(), pass_ai[w].end()), pass_ai[w].end());
            if (pass_ai[w].size() < R.allowed[w].size()) {
                std::vector<std::vector<int>> keep;
                for (int ai : pass_ai[w]) keep.push_back(R.allowed[w][ai]);
                R.allowed[w] = std::move(keep);
            }
        }
    }
    return R;
}

}  // namespace t2

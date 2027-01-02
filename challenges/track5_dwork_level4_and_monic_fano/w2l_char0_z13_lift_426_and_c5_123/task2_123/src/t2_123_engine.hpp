// t2_123_engine.hpp
// Wave 2j Thread 5j, Task 2_123.  C_5 / D_5 equivariant (1,2,3) complete
// intersections on the Dwork sextic fourfold F_{5/3} in P^5.
//
// Ambient Fourier coordinates y = (x_5, u_0, u_1, u_2, u_3, u_4) with C_5
// weights (0,0,1,2,3,4).  A C_5-stable ideal of shape (1,2,3) is I = (L,Q,C)
// with deg L = 1, deg Q = 2, deg C = 3 and every graded piece sigma-stable,
// which forces L, Q, C to be weight vectors modulo the lower pieces.
//
// Since L restricts to zero on H = V(L), membership F in (L,Q,C) is exactly
// F|_H in (Q|_H, C|_H) inside the degree-5 polynomial ring of H = P^4.  The
// search therefore works entirely inside H.  Every coordinate y_j of H chosen
// below is a C_5-weight vector, so every coordinate subspace of H is
// C_5-stable and usable as a restriction filter; the final filter is H itself,
// which makes the test exact.  Nothing assumes a regular sequence.

#pragma once

#include "t2_core.hpp"

#include <functional>

namespace t2j {

using namespace t2;

// ---------------------------------------------------------------------------
// generic sparse multiply through the monomial index tables (no MUL table)
// ---------------------------------------------------------------------------
inline Dense smul(const Dense& A, int da, const Dense& B, int db, int nv, int p) {
    const MonTab& TA = MT(nv, da);
    const MonTab& TB = MT(nv, db);
    const MonTab& TC = MT(nv, da + db);
    Dense C(TC.size(), 0);
    for (int i = 0; i < TA.size(); ++i) {
        if (!A[i]) continue;
        for (int j = 0; j < TB.size(); ++j) {
            if (!B[j]) continue;
            std::array<int, 6> m{};
            for (int t = 0; t < nv; ++t) m[t] = TA.mons[i][t] + TB.mons[j][t];
            int k = TC.idx.at(mon_key(m, nv));
            C[k] = addm(C[k], mulm(A[i], B[j], p), p);
        }
    }
    return C;
}

// ---------------------------------------------------------------------------
// A partially reduced linear system: rows of an RREF basis of a subspace of
// F_p^{nr}, used to pre-reduce the columns coming from a fixed generator.
// ---------------------------------------------------------------------------
struct RedBasis {
    int nr = 0;
    std::vector<std::vector<int>> rows;  // RREF rows
    std::vector<int> piv;                // pivot column of each row

    void clear(int n) { nr = n; rows.clear(); piv.clear(); }

    // reduce x in place against the current basis
    void reduce(std::vector<int>& x, int p) const {
        for (size_t r = 0; r < rows.size(); ++r) {
            int c = piv[r];
            int f = x[c];
            if (!f) continue;
            const std::vector<int>& R = rows[r];
            for (int j = c; j < nr; ++j)
                if (R[j]) x[j] = subm(x[j], mulm(f, R[j], p), p);
        }
    }
    // reduce and, if nonzero, append as a new basis row.  returns true if added.
    bool add(std::vector<int> x, int p) {
        reduce(x, p);
        int c = -1;
        for (int j = 0; j < nr; ++j)
            if (x[j]) { c = j; break; }
        if (c < 0) return false;
        int iv = invm(x[c], p);
        for (int j = c; j < nr; ++j) x[j] = mulm(x[j], iv, p);
        // back-substitute into existing rows to keep RREF
        for (size_t r = 0; r < rows.size(); ++r) {
            int f = rows[r][c];
            if (!f) continue;
            for (int j = c; j < nr; ++j)
                if (x[j]) rows[r][j] = subm(rows[r][j], mulm(f, x[j], p), p);
        }
        rows.push_back(std::move(x));
        piv.push_back(c);
        return true;
    }
};

// ---------------------------------------------------------------------------
// The five-coordinate model of H = V(L).
//   hb[j]  : the ambient coordinate vector of the j-th coordinate of H
//   hw[j]  : its C_5 weight
// ---------------------------------------------------------------------------
struct HModel {
    std::string name;
    std::vector<std::array<int, 6>> hb;
    std::vector<int> hw;
    Dense FH;  // F restricted to H, degree 6 in 5 variables
};

inline HModel make_H_weight0(const Dense& F6, int s, int t, int p) {
    // L = s x_5 + t u_0.  A spanning vector of W_0 cap H is (t, -s).
    HModel H;
    char buf[64];
    std::snprintf(buf, sizeof buf, "L=%dx5+%du0", s, t);
    H.name = buf;
    H.hb.assign(5, std::array<int, 6>{});
    H.hb[0] = {t, -s, 0, 0, 0, 0};
    for (int k = 1; k <= 4; ++k) H.hb[k][1 + k] = 1;
    H.hw = {0, 1, 2, 3, 4};
    Sub S;
    S.nv = 5;
    S.basis = H.hb;
    S.wt = H.hw;
    H.FH = restrict_form(F6, 6, S, p);
    return H;
}

inline HModel make_H_um(const Dense& F6, int m, int p) {
    // L = u_m.  H = V(u_m) has coordinates (x_5, u_0, u_k for k != m).
    HModel H;
    char buf[32];
    std::snprintf(buf, sizeof buf, "L=u%d", m);
    H.name = buf;
    H.hb.assign(5, std::array<int, 6>{});
    H.hb[0][0] = 1;  // x_5
    H.hb[1][1] = 1;  // u_0
    H.hw = {0, 0};
    int j = 2;
    for (int k = 1; k <= 4; ++k) {
        if (k == m) continue;
        H.hb[j][1 + k] = 1;
        H.hw.push_back(k);
        ++j;
    }
    Sub S;
    S.nv = 5;
    S.basis = H.hb;
    S.wt = H.hw;
    H.FH = restrict_form(F6, 6, S, p);
    return H;
}

// ---------------------------------------------------------------------------
// One restriction filter: a coordinate subspace of H given by a subset mask.
// All index lists are into the degree tables of H itself (nv = 5), so the
// restriction of a form is simply the sub-vector on monomials supported in S.
// ---------------------------------------------------------------------------
struct Flt {
    int mask = 0;
    int dim = 0;            // number of coordinates in S
    std::string name;
    std::vector<int> tgt;   // degree-6 weight-0 monomial indices supported in S
    std::vector<int> qm;    // degree-4 monomials of weight -wQ supported in S
    std::vector<int> cm;    // degree-3 monomials of weight -wC supported in S
    // product index tables: qprod[a*qm.size()+b] = index in tgt of (Qmon_a * qm_b)
    std::vector<int> qprod, cprod;
    std::vector<char> qvis, cvis;  // which Q / C monomials are visible
};

struct TypeCtx {
    int wQ = 0, wC = 0;
    std::vector<int> qmon;  // degree-2 monomials of H of weight wQ (indices in MT(5,2))
    std::vector<int> cmon;  // degree-3 monomials of H of weight wC (indices in MT(5,3))
    std::vector<Flt> flts;
};

inline int mon_support(const std::array<int, 6>& m, int nv) {
    int s = 0;
    for (int i = 0; i < nv; ++i)
        if (m[i]) s |= (1 << i);
    return s;
}

// Build the filter list for one H model and one weight type.
// `masks` is the ordered list of coordinate-subset masks to use.
inline TypeCtx build_type(const HModel& H, int wQ, int wC,
                          const std::vector<int>& masks) {
    TypeCtx T;
    T.wQ = wQ;
    T.wC = wC;
    T.qmon = weight_indices(5, 2, H.hw, wQ);
    T.cmon = weight_indices(5, 3, H.hw, wC);
    int negQ = (5 - wQ % 5) % 5, negC = (5 - wC % 5) % 5;

    const MonTab& T2 = MT(5, 2);
    const MonTab& T3 = MT(5, 3);
    const MonTab& T4 = MT(5, 4);
    const MonTab& T6 = MT(5, 6);

    for (int mask : masks) {
        Flt f;
        f.mask = mask;
        for (int i = 0; i < 5; ++i)
            if (mask & (1 << i)) ++f.dim;
        char buf[32];
        std::snprintf(buf, sizeof buf, "S%d%d%d%d%d", (mask >> 0) & 1, (mask >> 1) & 1,
                      (mask >> 2) & 1, (mask >> 3) & 1, (mask >> 4) & 1);
        f.name = buf;
        std::vector<int> tpos(T6.size(), -1);
        for (int i = 0; i < T6.size(); ++i) {
            if (mon_weight(T6.mons[i], H.hw, 5) != 0) continue;
            if ((mon_support(T6.mons[i], 5) & ~mask) == 0) {
                tpos[i] = int(f.tgt.size());
                f.tgt.push_back(i);
            }
        }
        for (int i = 0; i < T4.size(); ++i)
            if (mon_weight(T4.mons[i], H.hw, 5) == negQ &&
                (mon_support(T4.mons[i], 5) & ~mask) == 0)
                f.qm.push_back(i);
        for (int i = 0; i < T3.size(); ++i)
            if (mon_weight(T3.mons[i], H.hw, 5) == negC &&
                (mon_support(T3.mons[i], 5) & ~mask) == 0)
                f.cm.push_back(i);
        f.qvis.assign(T.qmon.size(), 0);
        f.cvis.assign(T.cmon.size(), 0);
        for (size_t a = 0; a < T.qmon.size(); ++a)
            f.qvis[a] = ((mon_support(T2.mons[T.qmon[a]], 5) & ~mask) == 0) ? 1 : 0;
        for (size_t a = 0; a < T.cmon.size(); ++a)
            f.cvis[a] = ((mon_support(T3.mons[T.cmon[a]], 5) & ~mask) == 0) ? 1 : 0;
        f.qprod.assign(T.qmon.size() * f.qm.size(), -1);
        for (size_t a = 0; a < T.qmon.size(); ++a) {
            if (!f.qvis[a]) continue;
            for (size_t b = 0; b < f.qm.size(); ++b) {
                std::array<int, 6> mm{};
                for (int t = 0; t < 5; ++t)
                    mm[t] = T2.mons[T.qmon[a]][t] + T4.mons[f.qm[b]][t];
                f.qprod[a * f.qm.size() + b] = tpos[T6.idx.at(mon_key(mm, 5))];
            }
        }
        f.cprod.assign(T.cmon.size() * f.cm.size(), -1);
        for (size_t a = 0; a < T.cmon.size(); ++a) {
            if (!f.cvis[a]) continue;
            for (size_t b = 0; b < f.cm.size(); ++b) {
                std::array<int, 6> mm{};
                for (int t = 0; t < 5; ++t)
                    mm[t] = T3.mons[T.cmon[a]][t] + T3.mons[f.cm[b]][t];
                f.cprod[a * f.cm.size() + b] = tpos[T6.idx.at(mon_key(mm, 5))];
            }
        }
        T.flts.push_back(std::move(f));
    }
    return T;
}

// enumerate the projective classes of F_p^n (leading nonzero coordinate = 1)
inline void enum_proj(int n, int p, const std::function<void(std::vector<int>&)>& f) {
    std::vector<int> v(n, 0);
    for (int lead = 0; lead < n; ++lead) {
        std::fill(v.begin(), v.end(), 0);
        v[lead] = 1 % p;
        int nf = n - lead - 1;
        std::vector<int> val(std::max(nf, 1), 0);
        while (true) {
            for (int i = 0; i < nf; ++i) v[lead + 1 + i] = val[i];
            f(v);
            int i = 0;
            while (i < nf) {
                if (++val[i] < p) break;
                val[i] = 0;
                ++i;
            }
            if (nf == 0 || i == nf) break;
        }
    }
}

// all coordinate-subset masks of H with at least one coordinate, ordered by
// popcount then value (so small subspaces are tested first)
inline std::vector<int> all_masks() {
    std::vector<int> v;
    for (int pc = 1; pc <= 5; ++pc)
        for (int m = 1; m < 32; ++m) {
            int c = 0;
            for (int i = 0; i < 5; ++i)
                if (m & (1 << i)) ++c;
            if (c == pc) v.push_back(m);
        }
    return v;
}

// ---------------------------------------------------------------------------
// Membership test of FH|_S in (Q|_S, C|_S), weight-graded, degree 6.
//   qc : coefficients of Q over T.qmon,  cc : coefficients of C over T.cmon
// ---------------------------------------------------------------------------
inline void build_qcols(const Flt& f, const std::vector<int>& qc, int p,
                        RedBasis& rb) {
    rb.clear(int(f.tgt.size()));
    int nq = int(qc.size()), nm = int(f.qm.size());
    std::vector<int> col(f.tgt.size());
    for (int b = 0; b < nm; ++b) {
        std::fill(col.begin(), col.end(), 0);
        for (int a = 0; a < nq; ++a) {
            if (!qc[a] || !f.qvis[a]) continue;
            int k = f.qprod[size_t(a) * nm + b];
            if (k < 0) continue;
            col[k] = addm(col[k], qc[a], p);
        }
        rb.add(col, p);
    }
}

// Scratch space so that the inner loop performs no heap allocation.
struct Scratch {
    std::vector<int> M;    // (nm+1) x nt row-major working matrix
    std::vector<int> piv;
    void ensure(int rows, int nt) {
        if ((int)M.size() < rows * nt) M.assign(size_t(rows) * nt, 0);
        if ((int)piv.size() < rows) piv.assign(rows, -1);
    }
};

inline bool member_after(const Flt& f, const RedBasis& rb, const std::vector<int>& cc,
                         const Dense& FH, int p, Scratch& sc) {
    int nt = int(f.tgt.size());
    int nc = int(cc.size()), nm = int(f.cm.size());
    sc.ensure(nm + 1, nt);
    int* M = sc.M.data();
    // rows 0..nm-1: the C columns reduced against rb;  row nm: the target.
    for (int b = 0; b < nm; ++b) {
        int* row = M + size_t(b) * nt;
        std::fill(row, row + nt, 0);
        for (int a = 0; a < nc; ++a) {
            if (!cc[a] || !f.cvis[a]) continue;
            int k = f.cprod[size_t(a) * nm + b];
            if (k < 0) continue;
            row[k] = addm(row[k], cc[a], p);
        }
        // reduce against the fixed Q basis
        for (size_t r = 0; r < rb.rows.size(); ++r) {
            int c = rb.piv[r];
            int fc = row[c];
            if (!fc) continue;
            const int* R = rb.rows[r].data();
            for (int j = c; j < nt; ++j)
                if (R[j]) row[j] = subm(row[j], mulm(fc, R[j], p), p);
        }
    }
    int* tg = M + size_t(nm) * nt;
    for (int i = 0; i < nt; ++i) tg[i] = FH[f.tgt[i]];
    for (size_t r = 0; r < rb.rows.size(); ++r) {
        int c = rb.piv[r];
        int fc = tg[c];
        if (!fc) continue;
        const int* R = rb.rows[r].data();
        for (int j = c; j < nt; ++j)
            if (R[j]) tg[j] = subm(tg[j], mulm(fc, R[j], p), p);
    }
    // eliminate the target against the nm reduced C columns
    int used = 0;
    for (int b = 0; b < nm && used < nt; ++b) {
        int* row = M + size_t(b) * nt;
        // reduce this row against the already-chosen pivots
        for (int r = 0; r < used; ++r) {
            int c = sc.piv[r];
            int fc = row[c];
            if (!fc) continue;
            const int* R = M + size_t(r) * nt;
            for (int j = c; j < nt; ++j)
                if (R[j]) row[j] = subm(row[j], mulm(fc, R[j], p), p);
        }
        int c = -1;
        for (int j = 0; j < nt; ++j)
            if (row[j]) { c = j; break; }
        if (c < 0) continue;
        int iv = invm(row[c], p);
        for (int j = c; j < nt; ++j) row[j] = mulm(row[j], iv, p);
        if (b != used) {
            int* dst = M + size_t(used) * nt;
            for (int j = 0; j < nt; ++j) std::swap(dst[j], row[j]);
        }
        sc.piv[used] = c;
        ++used;
    }
    for (int r = 0; r < used; ++r) {
        int c = sc.piv[r];
        int fc = tg[c];
        if (!fc) continue;
        const int* R = M + size_t(r) * nt;
        for (int j = c; j < nt; ++j)
            if (R[j]) tg[j] = subm(tg[j], mulm(fc, R[j], p), p);
    }
    for (int i = 0; i < nt; ++i)
        if (tg[i]) return false;
    return true;
}

}  // namespace t2j

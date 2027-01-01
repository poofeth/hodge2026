// t3_psi53_qlmf.cpp
// Wave 2h Thread 5h, Task 3: next structural step at Guillera psi = 5/3.
//
// Independent C++20 verifier (shares no code with the sympy companion tool
// tools/t3_psi53_exact.py) covering:
//   1. Construction of F_{5/3} in Fourier coordinates (x_5, u_0, u_1, u_2, u_3, u_4)
//      mod p, cross-checked against sum_j x_j^6 - 10 prod_j x_j in x coordinates
//      through an explicit fifth root of unity.
//   2. The V_0 functional lambda_{5/3} on S_12: the unique (up to scale) functional
//      supported on the 28 degree-12 monomials whose exponents are all congruent
//      modulo 6 that annihilates the degree-12 Jacobian ideal.
//   3. Exhaustive search over every C_5-stable (1,1,2) quadric-surface family in
//      P^5 for surfaces contained in X_{5/3}, over several primes, plus the same
//      search on planted positive controls.
//   4. Koszul matrix factorization of rank 8 with 4x4 blocks for a planted control
//      surface: exact division F = L1 Q1 + L2 Q2 + q G4, symbolic verification of
//      A B = B A = F I_4 over F_p[x], and the Kapustin-Li class det Jac in S_12.
//
// Build:  c++ -std=c++20 -O3 -pthread t3_psi53_qlmf.cpp -o t3_psi53_qlmf
// Run:    ./t3_psi53_qlmf --out data/t3_psi53_qlmf.json [--threads N] [--primes 11,31,61,331]
// Exit code 0 if and only if every self-check passes.

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <mutex>
#include <numeric>
#include <set>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

using Mon6 = std::array<int, 6>;
using Mon4 = std::array<int, 4>;

// ---------------------------------------------------------------------------
// modular arithmetic
// ---------------------------------------------------------------------------
static inline int addm(int a, int b, int p) { int r = a + b; return r >= p ? r - p : r; }
static inline int subm(int a, int b, int p) { int r = a - b; return r < 0 ? r + p : r; }
static inline int mulm(int a, int b, int p) { return int((long long)a * b % p); }

static int powm(long long a, long long e, int p) {
    long long r = 1 % p;
    a %= p;
    if (a < 0) a += p;
    while (e > 0) {
        if (e & 1) r = r * a % p;
        a = a * a % p;
        e >>= 1;
    }
    return int(r);
}
static int invm(int a, int p) { return powm(a, p - 2, p); }

// ---------------------------------------------------------------------------
// monomial bases
// ---------------------------------------------------------------------------
static void gen_mon_rec(int idx, int nv, int rem, std::vector<int>& cur, std::vector<std::vector<int>>& out) {
    if (idx == nv - 1) {
        cur[idx] = rem;
        out.push_back(cur);
        return;
    }
    for (int v = rem; v >= 0; --v) {
        cur[idx] = v;
        gen_mon_rec(idx + 1, nv, rem - v, cur, out);
    }
}

static std::vector<std::vector<int>> gen_monomials(int nv, int deg) {
    std::vector<std::vector<int>> out;
    std::vector<int> cur(nv, 0);
    gen_mon_rec(0, nv, deg, cur, out);
    return out;
}

static long long fact_tab[13] = {1, 1, 2, 6, 24, 120, 720, 5040, 40320, 362880, 3628800, 39916800, 479001600};

// ---------------------------------------------------------------------------
// F_psi in Fourier coordinates, built from scratch
//   F = x_5^6 + (1/5^5) sum_{|c|=6, weight(c)=0 mod 5} multinomial(6;c) u^c
//       - (6 psi / 5^5) x_5 det Circ(u_0..u_4)
// with weight(c) = sum_k k c_k and det Circ = sum_perm sgn prod_r u_{(perm[r]-r) mod 5}.
// ---------------------------------------------------------------------------
static std::map<Mon6, int> build_F_fourier(int p, int six_psi) {
    std::map<Mon6, int> F;
    int inv3125 = invm(powm(5, 5, p), p);

    Mon6 m0{};
    m0[0] = 6;
    F[m0] = 1 % p;

    auto c5 = gen_monomials(5, 6);
    for (const auto& c : c5) {
        int w = (c[1] + 2 * c[2] + 3 * c[3] + 4 * c[4]) % 5;
        if (w != 0) continue;
        long long mult = fact_tab[6];
        for (int k = 0; k < 5; ++k) mult /= fact_tab[c[k]];
        Mon6 m{};
        for (int k = 0; k < 5; ++k) m[1 + k] = c[k];
        F[m] = addm(F.count(m) ? F[m] : 0, mulm(int(mult % p), inv3125, p), p);
    }

    if (six_psi % p != 0) {
        int neg_s = subm(0, mulm(six_psi % p, inv3125, p), p);
        std::array<int, 5> perm = {0, 1, 2, 3, 4};
        do {
            int inv_cnt = 0;
            for (int a = 0; a < 5; ++a)
                for (int b = a + 1; b < 5; ++b)
                    if (perm[a] > perm[b]) ++inv_cnt;
            int term = (inv_cnt & 1) ? subm(0, neg_s, p) : neg_s;
            Mon6 m{};
            m[0] = 1;
            for (int r = 0; r < 5; ++r) m[1 + ((perm[r] - r + 5) % 5)] += 1;
            F[m] = addm(F.count(m) ? F[m] : 0, term, p);
        } while (std::next_permutation(perm.begin(), perm.end()));
    }

    for (auto it = F.begin(); it != F.end();) {
        if (it->second % p == 0) it = F.erase(it);
        else ++it;
    }
    return F;
}

// Cross-check: evaluate the Fourier form at u = (Fourier transform of random x)
// and compare against sum_j x_j^6 - six_psi prod_j x_j.  Requires p = 1 mod 5.
static bool cross_check_fourier(const std::map<Mon6, int>& F, int p, int six_psi, std::string& msg) {
    if (p % 5 != 1) { msg = "p is not 1 mod 5"; return false; }
    int zeta = 0;
    for (int g = 2; g < p; ++g) {
        int z = powm(g, (p - 1) / 5, p);
        if (z != 1) { zeta = z; break; }
    }
    if (!zeta) { msg = "no primitive fifth root of unity"; return false; }
    if (powm(zeta, 5, p) != 1 % p) { msg = "zeta^5 != 1"; return false; }

    uint64_t st = 0x9E3779B97F4A7C15ull;
    auto nxt = [&]() { st ^= st << 13; st ^= st >> 7; st ^= st << 17; return int(st % uint64_t(p)); };

    for (int trial = 0; trial < 12; ++trial) {
        int xs[6];
        for (int i = 0; i < 6; ++i) xs[i] = nxt();
        int us[5];
        for (int k = 0; k < 5; ++k) {
            int acc = 0;
            for (int j = 0; j < 5; ++j) acc = addm(acc, mulm(powm(zeta, ((-j * k) % 5 + 5) % 5, p), xs[j], p), p);
            us[k] = acc;
        }
        int pt[6] = {xs[5], us[0], us[1], us[2], us[3], us[4]};
        int lhs = 0;
        for (const auto& [m, c] : F) {
            int t = c;
            for (int i = 0; i < 6; ++i) t = mulm(t, powm(pt[i], m[i], p), p);
            lhs = addm(lhs, t, p);
        }
        int rhs = 0;
        for (int i = 0; i < 6; ++i) rhs = addm(rhs, powm(xs[i], 6, p), p);
        int pr = 1 % p;
        for (int i = 0; i < 6; ++i) pr = mulm(pr, xs[i], p);
        rhs = subm(rhs, mulm(six_psi % p, pr, p), p);
        if (lhs != rhs) { msg = "Fourier substitution mismatch"; return false; }
    }
    msg = "ok";
    return true;
}

// ---------------------------------------------------------------------------
// Part B: the V_0 functional lambda_{5/3}, computed in x coordinates.
//   dF/dx_i = 6 x_i^5 - six_psi * prod_{j != i} x_j
// ---------------------------------------------------------------------------
struct LambdaResult {
    int p = 0;
    int n_v0 = 0;
    int rank = 0;
    int nullity = 0;
    std::vector<Mon6> v0;
    std::vector<int> lambda;
};

static LambdaResult compute_lambda_v0(int p, int six_psi) {
    LambdaResult R;
    R.p = p;
    auto m12 = gen_monomials(6, 12);
    std::map<Mon6, int> v0idx;
    for (const auto& a : m12) {
        int r = a[0] % 6;
        bool allsame = true;
        for (int i = 1; i < 6; ++i)
            if (a[i] % 6 != r) { allsame = false; break; }
        if (allsame) {
            Mon6 key{};
            for (int i = 0; i < 6; ++i) key[i] = a[i];
            v0idx[key] = int(R.v0.size());
            R.v0.push_back(key);
        }
    }
    R.n_v0 = int(R.v0.size());
    int nc = R.n_v0;

    std::vector<std::vector<int>> rows;
    auto m7 = gen_monomials(6, 7);
    for (const auto& mm : m7) {
        for (int i = 0; i < 6; ++i) {
            std::vector<int> row(nc, 0);
            Mon6 a1{};
            for (int k = 0; k < 6; ++k) a1[k] = mm[k];
            a1[i] += 5;
            auto it1 = v0idx.find(a1);
            if (it1 != v0idx.end()) row[it1->second] = addm(row[it1->second], 6 % p, p);
            Mon6 a2{};
            bool ok2 = true;
            for (int k = 0; k < 6; ++k) a2[k] = mm[k] + 1;
            a2[i] -= 1;
            if (a2[i] < 0) ok2 = false;
            if (ok2) {
                auto it2 = v0idx.find(a2);
                if (it2 != v0idx.end()) row[it2->second] = subm(row[it2->second], six_psi % p, p);
            }
            bool nz = false;
            for (int c : row)
                if (c) { nz = true; break; }
            if (nz) rows.push_back(std::move(row));
        }
    }

    // reduced row echelon form over F_p
    int nr = int(rows.size());
    std::vector<int> piv_cols;
    int rk = 0;
    for (int c = 0; c < nc && rk < nr; ++c) {
        int piv = -1;
        for (int r = rk; r < nr; ++r)
            if (rows[r][c]) { piv = r; break; }
        if (piv < 0) continue;
        std::swap(rows[rk], rows[piv]);
        int iv = invm(rows[rk][c], p);
        for (int j = c; j < nc; ++j) rows[rk][j] = mulm(rows[rk][j], iv, p);
        for (int r = 0; r < nr; ++r) {
            if (r == rk || !rows[r][c]) continue;
            int f = rows[r][c];
            for (int j = c; j < nc; ++j) rows[r][j] = subm(rows[r][j], mulm(f, rows[rk][j], p), p);
        }
        piv_cols.push_back(c);
        ++rk;
    }
    R.rank = rk;
    R.nullity = nc - rk;
    std::set<int> pset(piv_cols.begin(), piv_cols.end());
    std::vector<int> frees;
    for (int c = 0; c < nc; ++c)
        if (!pset.count(c)) frees.push_back(c);
    if (R.nullity >= 1) {
        int fc = frees[0];
        R.lambda.assign(nc, 0);
        R.lambda[fc] = 1 % p;
        for (int ri = 0; ri < rk; ++ri) R.lambda[piv_cols[ri]] = subm(0, rows[ri][fc], p);
    }
    return R;
}

// ---------------------------------------------------------------------------
// Part C: C_5-stable (1,1,2) quadric-surface families.
//
// A C_5-stable 2-dimensional space of linear forms is the direct sum of its
// weight pieces.  With weights 0 (x_5, u_0) and k (u_k) the possibilities are
//   family A{j,k}: ideal (u_a, u_b), Lambda coordinates (x_5, u_0, u_j, u_k)
//                  with j + k = 0 mod 5, quadric weight 0,
//                  q = q20 x_5^2 + q11 x_5 u_0 + q02 u_0^2 + u_j u_k
//   family B_m:    ideal (s x_5 + t u_0, u_m), quadric weight w = 2m mod 5,
//                  q = z u_w + c u_p u_q with {p,q} = {1,2,3,4} \ {m, w}
//   family C:      ideal (x_5, u_0), quadric weight 0,
//                  q = a u_1 u_4 + u_2 u_3
// In every case q has the shape v_elim * v_partner + Rst(o1, o2) with Rst a
// binary quadratic form, so eliminating v_elim and clearing v_partner^6 turns
// "F restricted to Lambda lies in (q)" into the vanishing of a degree-12 form
// in (v_partner, o1, o2).  That equivalence uses only that {q = 0} is
// irreducible (rank 4) and that {q = 0, v_partner != 0} is dense in it.
// ---------------------------------------------------------------------------

// A term of F restricted to Lambda, in the four Lambda coordinates.
struct LTerm {
    int k;     // exponent of v_elim
    int ep;    // exponent of v_partner
    int e1;    // exponent of o1
    int e2;    // exponent of o2
    int c;     // coefficient
};

// Restrict F to Lambda and order the coordinates as (elim, partner, o1, o2).
// amb[i] gives, for Lambda coordinate i, the ambient variable index, or -1.
// The caller pre-substitutes anything else (for example u_0 = -s x_5).
struct FamilySetup {
    std::vector<LTerm> terms;
    bool ok = true;
};

// Generic restriction: zero_vars are set to zero; lin_sub (if used) replaces
// ambient variable lin_var by coef * ambient variable lin_target.
static FamilySetup restrict_to_lambda(const std::map<Mon6, int>& F, int p,
                                      const std::array<int, 4>& amb_order,
                                      const std::vector<int>& zero_vars,
                                      int lin_var, int lin_target, int lin_coef) {
    FamilySetup out;
    std::map<Mon4, int> acc;
    for (const auto& [m, c] : F) {
        bool dead = false;
        for (int z : zero_vars)
            if (m[z] > 0) { dead = true; break; }
        if (dead) continue;
        int coef = c;
        Mon6 mm = m;
        if (lin_var >= 0 && mm[lin_var] > 0) {
            // x_{lin_var} = lin_coef * x_{lin_target}
            coef = mulm(coef, powm(lin_coef, mm[lin_var], p), p);
            mm[lin_target] += mm[lin_var];
            mm[lin_var] = 0;
        }
        Mon4 key{};
        int used = 0;
        for (int i = 0; i < 4; ++i) {
            int av = amb_order[i];
            key[i] = (av >= 0) ? mm[av] : 0;
            used += key[i];
        }
        int tot = 0;
        for (int i = 0; i < 6; ++i) tot += mm[i];
        if (used != tot) { out.ok = false; return out; }
        acc[key] = addm(acc.count(key) ? acc[key] : 0, coef, p);
    }
    for (const auto& [k, v] : acc)
        if (v % p) out.terms.push_back({k[0], k[1], k[2], k[3], v % p});
    return out;
}

// Cleared form R in (v_partner, o1, o2): for each term,
//   coeff * (-Rst)^k * partner^{6-k+ep} * o1^{e1} * o2^{e2}
// Rst = A2 o1^2 + B2 o1 o2 + C2 o2^2.
// Returns coefficients indexed by (exp_partner, exp_o1) with exp_o2 implied.
struct ClearedForm {
    // deg 12 in three variables; index [a][b] with a = exp partner, b = exp o1
    std::array<std::array<int, 13>, 13> c{};
    void clear() { for (auto& row : c) row.fill(0); }
};

static void build_cleared(const std::vector<LTerm>& terms, int A2, int B2, int C2, int p, ClearedForm& out) {
    out.clear();
    // binary powers of (-Rst): negRst[k] holds coefficients of o1^i o2^{2k-i}
    static thread_local std::array<std::array<int, 13>, 7> pw;
    for (auto& row : pw) row.fill(0);
    pw[0][0] = 1 % p;
    int nA = subm(0, A2 % p, p), nB = subm(0, B2 % p, p), nC = subm(0, C2 % p, p);
    for (int k = 1; k <= 6; ++k) {
        for (int i = 0; i <= 2 * (k - 1); ++i) {
            int v = pw[k - 1][i];
            if (!v) continue;
            pw[k][i + 2] = addm(pw[k][i + 2], mulm(v, nA, p), p);
            pw[k][i + 1] = addm(pw[k][i + 1], mulm(v, nB, p), p);
            pw[k][i + 0] = addm(pw[k][i + 0], mulm(v, nC, p), p);
        }
    }
    for (const auto& t : terms) {
        int pexp = 6 - t.k + t.ep;
        if (pexp < 0 || pexp > 12) continue;
        for (int i = 0; i <= 2 * t.k; ++i) {
            int v = pw[t.k][i];
            if (!v) continue;
            int b = t.e1 + i;
            if (b > 12) continue;
            out.c[pexp][b] = addm(out.c[pexp][b], mulm(v, t.c, p), p);
        }
    }
}

static bool cleared_is_zero(const ClearedForm& R) {
    for (const auto& row : R.c)
        for (int v : row)
            if (v) return false;
    return true;
}

// Fast evaluation of the cleared form at a fixed sample point.
static int eval_cleared_at(const std::vector<LTerm>& terms, int A2, int B2, int C2,
                           const int* powP, const int* pow1, const int* pow2,
                           int Y1, int Y2, int p) {
    int rst = addm(addm(mulm(A2, mulm(Y1, Y1, p), p), mulm(B2, mulm(Y1, Y2, p), p), p),
                   mulm(C2, mulm(Y2, Y2, p), p), p);
    int nrst = subm(0, rst, p);
    int npw[7];
    npw[0] = 1 % p;
    for (int k = 1; k <= 6; ++k) npw[k] = mulm(npw[k - 1], nrst, p);
    int acc = 0;
    for (const auto& t : terms) {
        int pexp = 6 - t.k + t.ep;
        if (pexp < 0) continue;
        int v = mulm(t.c, npw[t.k], p);
        v = mulm(v, powP[pexp], p);
        v = mulm(v, pow1[t.e1], p);
        v = mulm(v, pow2[t.e2], p);
        acc = addm(acc, v, p);
    }
    return acc;
}

// ---------------------------------------------------------------------------
// remainder of F|_Lambda modulo q (used to build planted controls)
// ---------------------------------------------------------------------------
static std::vector<LTerm> remainder_mod_q(const std::vector<LTerm>& terms, int A2, int B2, int C2, int p) {
    // repeatedly replace v_elim * v_partner by -(A2 o1^2 + B2 o1 o2 + C2 o2^2)
    std::map<Mon4, int> cur;
    for (const auto& t : terms) cur[{t.k, t.ep, t.e1, t.e2}] = t.c;
    bool changed = true;
    while (changed) {
        changed = false;
        std::map<Mon4, int> nxt;
        for (const auto& [m, c] : cur) {
            if (c % p == 0) continue;
            if (m[0] >= 1 && m[1] >= 1) {
                int base_k = m[0] - 1, base_p = m[1] - 1;
                int nA = subm(0, A2 % p, p), nB = subm(0, B2 % p, p), nC = subm(0, C2 % p, p);
                Mon4 t1 = {base_k, base_p, m[2] + 2, m[3]};
                Mon4 t2 = {base_k, base_p, m[2] + 1, m[3] + 1};
                Mon4 t3 = {base_k, base_p, m[2], m[3] + 2};
                nxt[t1] = addm(nxt.count(t1) ? nxt[t1] : 0, mulm(c, nA, p), p);
                nxt[t2] = addm(nxt.count(t2) ? nxt[t2] : 0, mulm(c, nB, p), p);
                nxt[t3] = addm(nxt.count(t3) ? nxt[t3] : 0, mulm(c, nC, p), p);
                changed = true;
            } else {
                nxt[m] = addm(nxt.count(m) ? nxt[m] : 0, c, p);
            }
        }
        cur.swap(nxt);
    }
    std::vector<LTerm> out;
    for (const auto& [m, c] : cur)
        if (c % p) out.push_back({m[0], m[1], m[2], m[3], c % p});
    return out;
}

// ---------------------------------------------------------------------------
// family descriptors
// ---------------------------------------------------------------------------
struct Family {
    std::string name;
    std::string ideal;
    int q_weight = 0;
    // ambient indices: 0 = x_5, 1 = u_0, 2..5 = u_1..u_4
    std::array<int, 4> amb_order{};   // (elim, partner, o1, o2)
    std::vector<int> zero_vars;
    int lin_var = -1, lin_target = -1;  // for family B chart t != 0
    bool has_s_param = false;
    bool rst_is_ab = false;   // Rst = param * o1 * o2   (families B and C)
    bool rst_is_binary = false;  // Rst = q20 o1^2 + q11 o1 o2 + q02 o2^2 (family A)
};

static std::vector<Family> build_families() {
    std::vector<Family> out;
    // family A: keep pairs summing to 0 mod 5
    for (auto keep : std::vector<std::pair<int, int>>{{1, 4}, {2, 3}}) {
        Family f;
        f.name = "A" + std::to_string(keep.first) + std::to_string(keep.second);
        f.ideal = "(u_a, u_b) with {a,b} complementary";
        f.q_weight = 0;
        // q = q20 x_5^2 + q11 x_5 u_0 + q02 u_0^2 + u_keep1 u_keep2
        // elim = u_keep1, partner = u_keep2, o1 = x_5, o2 = u_0
        f.amb_order = {1 + keep.first, 1 + keep.second, 0, 1};
        for (int k = 1; k <= 4; ++k)
            if (k != keep.first && k != keep.second) f.zero_vars.push_back(1 + k);
        f.rst_is_binary = true;
        out.push_back(f);
    }
    // family B_m, both charts
    for (int m = 1; m <= 4; ++m) {
        int w = (2 * m) % 5;
        std::vector<int> rest;
        for (int k = 1; k <= 4; ++k)
            if (k != m && k != w) rest.push_back(k);
        if (rest.size() != 2) continue;
        {
            Family f;
            f.name = "B" + std::to_string(m) + "_t_nonzero";
            f.ideal = "(s x_5 + u_0, u_" + std::to_string(m) + ")";
            f.q_weight = w;
            // z = x_5, q = x_5 u_w + c u_p u_q
            f.amb_order = {0, 1 + w, 1 + rest[0], 1 + rest[1]};
            f.zero_vars.push_back(1 + m);
            f.lin_var = 1;     // u_0
            f.lin_target = 0;  // x_5
            f.has_s_param = true;
            f.rst_is_ab = true;
            out.push_back(f);
        }
        {
            Family f;
            f.name = "B" + std::to_string(m) + "_t_zero";
            f.ideal = "(x_5, u_" + std::to_string(m) + ")";
            f.q_weight = w;
            f.amb_order = {1, 1 + w, 1 + rest[0], 1 + rest[1]};
            f.zero_vars.push_back(0);
            f.zero_vars.push_back(1 + m);
            f.rst_is_ab = true;
            out.push_back(f);
        }
    }
    // family C
    {
        Family f;
        f.name = "C";
        f.ideal = "(x_5, u_0)";
        f.q_weight = 0;
        // q = a u_1 u_4 + u_2 u_3; eliminate u_2 with partner u_3
        f.amb_order = {1 + 2, 1 + 3, 1 + 1, 1 + 4};
        f.zero_vars.push_back(0);
        f.zero_vars.push_back(1);
        f.rst_is_ab = true;
        out.push_back(f);
    }
    return out;
}

struct Solution {
    std::string family;
    int p = 0;
    int s = -1;
    int q20 = 0, q11 = 0, q02 = 0;  // family A
    int c = 0;                      // families B and C
};

// Exhaustive search within one family over F_p.
static std::vector<Solution> search_family(const std::map<Mon6, int>& F, const Family& fam, int p,
                                           int nthreads, long long& candidates_out) {
    std::vector<Solution> sols;
    std::mutex mtx;
    long long cands = 0;

    int s_lo = 0, s_hi = 0;
    if (fam.has_s_param) { s_lo = 0; s_hi = p - 1; }

    for (int s = s_lo; s <= s_hi; ++s) {
        int lin_coef = 0;
        if (fam.lin_var >= 0) lin_coef = subm(0, s % p, p);  // u_0 = -s x_5
        FamilySetup setup = restrict_to_lambda(F, p, fam.amb_order, fam.zero_vars,
                                               fam.lin_var, fam.lin_target, lin_coef);
        if (!setup.ok) continue;
        const std::vector<LTerm>& terms = setup.terms;

        // three fixed sample points (partner, o1, o2) with partner != 0
        const int NS = 3;
        int SP[NS][3];
        {
            uint64_t st = 0xD1B54A32D192ED03ull ^ uint64_t(p) ^ (uint64_t(s) << 32);
            auto nxt = [&]() { st ^= st << 13; st ^= st >> 7; st ^= st << 17; return int(st % uint64_t(p)); };
            for (int i = 0; i < NS; ++i) {
                int P = 0;
                while (P == 0) P = nxt();
                SP[i][0] = P;
                SP[i][1] = nxt();
                SP[i][2] = nxt();
            }
        }
        std::vector<std::array<std::vector<int>, 3>> pows(NS);
        for (int i = 0; i < NS; ++i) {
            for (int v = 0; v < 3; ++v) {
                pows[i][v].assign(14, 1 % p);
                for (int e = 1; e <= 13; ++e) pows[i][v][e] = mulm(pows[i][v][e - 1], SP[i][v], p);
            }
        }

        auto worker = [&](int tid) {
            std::vector<Solution> loc;
            long long lc = 0;
            ClearedForm R;
            if (fam.rst_is_binary) {
                for (int q20 = tid; q20 < p; q20 += nthreads) {
                    for (int q11 = 0; q11 < p; ++q11) {
                        for (int q02 = 0; q02 < p; ++q02) {
                            ++lc;
                            bool pass = true;
                            for (int i = 0; i < NS && pass; ++i) {
                                int v = eval_cleared_at(terms, q20, q11, q02,
                                                        pows[i][0].data(), pows[i][1].data(), pows[i][2].data(),
                                                        SP[i][1], SP[i][2], p);
                                if (v) pass = false;
                            }
                            if (!pass) continue;
                            build_cleared(terms, q20, q11, q02, p, R);
                            if (cleared_is_zero(R)) {
                                Solution so;
                                so.family = fam.name;
                                so.p = p;
                                so.s = fam.has_s_param ? s : -1;
                                so.q20 = q20; so.q11 = q11; so.q02 = q02;
                                so.c = 1 % p;
                                loc.push_back(so);
                            }
                        }
                    }
                }
            } else {
                // Rst = c * o1 * o2, c != 0 required for rank 4 but scan all c
                for (int c = tid; c < p; c += nthreads) {
                    ++lc;
                    bool pass = true;
                    for (int i = 0; i < NS && pass; ++i) {
                        int v = eval_cleared_at(terms, 0, c, 0,
                                                pows[i][0].data(), pows[i][1].data(), pows[i][2].data(),
                                                SP[i][1], SP[i][2], p);
                        if (v) pass = false;
                    }
                    if (!pass) continue;
                    build_cleared(terms, 0, c, 0, p, R);
                    if (cleared_is_zero(R)) {
                        Solution so;
                        so.family = fam.name;
                        so.p = p;
                        so.s = fam.has_s_param ? s : -1;
                        so.c = c;
                        loc.push_back(so);
                    }
                }
            }
            std::lock_guard<std::mutex> lk(mtx);
            cands += lc;
            sols.insert(sols.end(), loc.begin(), loc.end());
        };

        std::vector<std::thread> pool;
        int nt = std::max(1, nthreads);
        for (int t = 0; t < nt; ++t) pool.emplace_back(worker, t);
        for (auto& th : pool) th.join();
    }
    candidates_out = cands;
    std::sort(sols.begin(), sols.end(), [](const Solution& a, const Solution& b) {
        if (a.s != b.s) return a.s < b.s;
        if (a.q20 != b.q20) return a.q20 < b.q20;
        if (a.q11 != b.q11) return a.q11 < b.q11;
        if (a.q02 != b.q02) return a.q02 < b.q02;
        return a.c < b.c;
    });
    return sols;
}

// Build a planted control: F minus the exact remainder of F|_Lambda modulo a
// chosen rank-4 semi-invariant quadric, lifted back to the ambient ring.
static std::map<Mon6, int> plant_control(const std::map<Mon6, int>& F, const Family& fam, int p,
                                         int A2, int B2, int C2, int s_val, bool& ok) {
    ok = false;
    int lin_coef = 0;
    if (fam.lin_var >= 0) lin_coef = subm(0, s_val % p, p);
    FamilySetup setup = restrict_to_lambda(F, p, fam.amb_order, fam.zero_vars,
                                           fam.lin_var, fam.lin_target, lin_coef);
    if (!setup.ok) return {};
    auto rem = remainder_mod_q(setup.terms, A2, B2, C2, p);
    std::map<Mon6, int> Fc = F;
    for (const auto& t : rem) {
        Mon6 m{};
        int ex[4] = {t.k, t.ep, t.e1, t.e2};
        for (int i = 0; i < 4; ++i) {
            int av = fam.amb_order[i];
            if (av < 0) return {};
            m[av] += ex[i];
        }
        Fc[m] = subm(Fc.count(m) ? Fc[m] : 0, t.c, p);
    }
    for (auto it = Fc.begin(); it != Fc.end();) {
        if (it->second % p == 0) it = Fc.erase(it);
        else ++it;
    }
    ok = true;
    return Fc;
}

// ---------------------------------------------------------------------------
// Koszul matrix factorization of rank 8 with 4x4 blocks
// ---------------------------------------------------------------------------
using Poly6 = std::map<Mon6, int>;

static void poly_add_scaled(Poly6& dst, const Poly6& src, int sc, int p) {
    sc = ((sc % p) + p) % p;
    if (!sc) return;
    for (const auto& [m, c] : src) {
        int nv = addm(dst.count(m) ? dst[m] : 0, mulm(sc, c, p), p);
        if (nv) dst[m] = nv;
        else dst.erase(m);
    }
}

static Poly6 poly_mul(const Poly6& A, const Poly6& B, int p) {
    Poly6 C;
    for (const auto& [ma, ca] : A)
        for (const auto& [mb, cb] : B) {
            Mon6 mc{};
            for (int k = 0; k < 6; ++k) mc[k] = ma[k] + mb[k];
            int nv = addm(C.count(mc) ? C[mc] : 0, mulm(ca, cb, p), p);
            if (nv) C[mc] = nv;
            else C.erase(mc);
        }
    return C;
}

static Poly6 poly_deriv(const Poly6& A, int var, int p) {
    Poly6 D;
    for (const auto& [m, c] : A) {
        if (m[var] == 0) continue;
        Mon6 dm = m;
        int e = dm[var];
        dm[var] -= 1;
        int nv = addm(D.count(dm) ? D[dm] : 0, mulm(c, e % p, p), p);
        if (nv) D[dm] = nv;
        else D.erase(dm);
    }
    return D;
}

// Exact division F = f1 g1 + f2 g2 + f3 g3 for f1 = x_{piv1}, f2 = x_{piv2},
// f3 = q.  Peels the two pivot variables, then divides the rest by q.
struct KoszulData {
    Poly6 f1, f2, f3, g1, g2, g3;
    bool division_exact = false;
    bool mf_verified = false;
    int detjac_terms = 0;
    bool detjac_nonzero = false;
    std::vector<int> detjac_v0;
};

static bool divide_by_quadric(const Poly6& Rin, const Poly6& q, int p, Poly6& quo) {
    // q is of the form v_elim v_partner + Rst; divide by repeated lead reduction
    // using the lexicographically first monomial of q as the lead term.
    Poly6 R = Rin;
    quo.clear();
    if (q.empty()) return false;
    Mon6 lead = q.begin()->first;
    int lead_c = q.begin()->second;
    int ilead = invm(lead_c, p);
    int guard = 0;
    while (!R.empty() && guard++ < 200000) {
        // find a monomial of R divisible by lead
        auto it = R.begin();
        bool found = false;
        for (; it != R.end(); ++it) {
            bool div = true;
            for (int k = 0; k < 6; ++k)
                if (it->first[k] < lead[k]) { div = false; break; }
            if (div) { found = true; break; }
        }
        if (!found) break;
        Mon6 gm{};
        for (int k = 0; k < 6; ++k) gm[k] = it->first[k] - lead[k];
        int fac = mulm(it->second, ilead, p);
        int nv = addm(quo.count(gm) ? quo[gm] : 0, fac, p);
        if (nv) quo[gm] = nv; else quo.erase(gm);
        Poly6 shift;
        shift[gm] = fac;
        Poly6 prod = poly_mul(shift, q, p);
        poly_add_scaled(R, prod, p - 1, p);
    }
    return R.empty();
}

static KoszulData build_koszul(const Poly6& F, int piv1, int piv2, const Poly6& q, int p) {
    KoszulData K;
    Mon6 e1{}, e2{};
    e1[piv1] = 1;
    e2[piv2] = 1;
    K.f1[e1] = 1 % p;
    K.f2[e2] = 1 % p;
    K.f3 = q;

    Poly6 R = F;
    // peel f1 = x_{piv1}
    {
        Poly6 g;
        Poly6 nxt;
        for (const auto& [m, c] : R) {
            if (m[piv1] > 0) {
                Mon6 gm = m;
                gm[piv1] -= 1;
                int nv = addm(g.count(gm) ? g[gm] : 0, c, p);
                if (nv) g[gm] = nv; else g.erase(gm);
            } else {
                nxt[m] = c;
            }
        }
        K.g1 = g;
        R = nxt;
    }
    // peel f2 = x_{piv2}
    {
        Poly6 g;
        Poly6 nxt;
        for (const auto& [m, c] : R) {
            if (m[piv2] > 0) {
                Mon6 gm = m;
                gm[piv2] -= 1;
                int nv = addm(g.count(gm) ? g[gm] : 0, c, p);
                if (nv) g[gm] = nv; else g.erase(gm);
            } else {
                nxt[m] = c;
            }
        }
        K.g2 = g;
        R = nxt;
    }
    Poly6 quo;
    K.division_exact = divide_by_quadric(R, q, p, quo);
    K.g3 = quo;

    // verify F = f1 g1 + f2 g2 + f3 g3
    Poly6 chk;
    poly_add_scaled(chk, poly_mul(K.f1, K.g1, p), 1, p);
    poly_add_scaled(chk, poly_mul(K.f2, K.g2, p), 1, p);
    poly_add_scaled(chk, poly_mul(K.f3, K.g3, p), 1, p);
    poly_add_scaled(chk, F, p - 1, p);
    if (!chk.empty()) K.division_exact = false;

    // 4x4 Koszul blocks
    //  A = [[0, f1, f2, f3], [f1, 0, g3, -g2], [f2, -g3, 0, g1], [f3, g2, -g1, 0]]
    //  B = [[0, g1, g2, g3], [g1, 0, -f3, f2], [g2, f3, 0, -f1], [g3, -f2, f1, 0]]
    Poly6 A[4][4], Bm[4][4];
    auto setp = [&](Poly6 M[4][4], int i, int j, const Poly6& src, int sgn) {
        poly_add_scaled(M[i][j], src, sgn, p);
    };
    setp(A, 0, 1, K.f1, 1); setp(A, 0, 2, K.f2, 1); setp(A, 0, 3, K.f3, 1);
    setp(A, 1, 0, K.f1, 1); setp(A, 1, 2, K.g3, 1); setp(A, 1, 3, K.g2, -1);
    setp(A, 2, 0, K.f2, 1); setp(A, 2, 1, K.g3, -1); setp(A, 2, 3, K.g1, 1);
    setp(A, 3, 0, K.f3, 1); setp(A, 3, 1, K.g2, 1); setp(A, 3, 2, K.g1, -1);

    setp(Bm, 0, 1, K.g1, 1); setp(Bm, 0, 2, K.g2, 1); setp(Bm, 0, 3, K.g3, 1);
    setp(Bm, 1, 0, K.g1, 1); setp(Bm, 1, 2, K.f3, -1); setp(Bm, 1, 3, K.f2, 1);
    setp(Bm, 2, 0, K.g2, 1); setp(Bm, 2, 1, K.f3, 1); setp(Bm, 2, 3, K.f1, -1);
    setp(Bm, 3, 0, K.g3, 1); setp(Bm, 3, 1, K.f2, -1); setp(Bm, 3, 2, K.f1, 1);

    K.mf_verified = true;
    for (int i = 0; i < 4 && K.mf_verified; ++i)
        for (int j = 0; j < 4 && K.mf_verified; ++j) {
            Poly6 ab, ba;
            for (int k = 0; k < 4; ++k) {
                if (!A[i][k].empty() && !Bm[k][j].empty()) poly_add_scaled(ab, poly_mul(A[i][k], Bm[k][j], p), 1, p);
                if (!Bm[i][k].empty() && !A[k][j].empty()) poly_add_scaled(ba, poly_mul(Bm[i][k], A[k][j], p), 1, p);
            }
            Poly6 want;
            if (i == j) want = F;
            Poly6 d1 = ab, d2 = ba;
            poly_add_scaled(d1, want, p - 1, p);
            poly_add_scaled(d2, want, p - 1, p);
            if (!d1.empty() || !d2.empty()) K.mf_verified = false;
        }

    // Kapustin-Li class: det of the 6x6 Jacobian of (f1, g1, f2, g2, f3, g3).
    // Rows 1 and 3 (gradients of the two linear forms) are constant, so expand
    // along them: sum over column pairs (c0 < c1) of the constant 2x2 minor times
    // the 4x4 polynomial determinant of the remaining rows and columns.
    {
        Poly6 dg1[6], dg2[6], dq[6], dg3[6];
        for (int k = 0; k < 6; ++k) {
            dg1[k] = poly_deriv(K.g1, k, p);
            dg2[k] = poly_deriv(K.g2, k, p);
            dq[k] = poly_deriv(K.f3, k, p);
            dg3[k] = poly_deriv(K.g3, k, p);
        }
        // 2x2 minors of rows (dq, dg3) and of rows (dg1, dg2)
        Poly6 minQG[6][6], minGG[6][6];
        for (int a = 0; a < 6; ++a)
            for (int b = a + 1; b < 6; ++b) {
                Poly6 t1 = poly_mul(dq[a], dg3[b], p);
                poly_add_scaled(t1, poly_mul(dq[b], dg3[a], p), p - 1, p);
                minQG[a][b] = t1;
                Poly6 t2 = poly_mul(dg1[a], dg2[b], p);
                poly_add_scaled(t2, poly_mul(dg1[b], dg2[a], p), p - 1, p);
                minGG[a][b] = t2;
            }
        Poly6 det6;
        for (int c0 = 0; c0 < 6; ++c0)
            for (int c1 = c0 + 1; c1 < 6; ++c1) {
                // constant 2x2 minor of rows (grad f1, grad f2) on columns (c0, c1)
                int m11 = (piv1 == c0) ? 1 : 0, m12 = (piv1 == c1) ? 1 : 0;
                int m21 = (piv2 == c0) ? 1 : 0, m22 = (piv2 == c1) ? 1 : 0;
                int mL = subm(mulm(m11, m22, p), mulm(m12, m21, p), p);
                if (!mL) continue;
                int sgnL = (((c0 + c1 + 1) & 1) ? p - 1 : 1);
                int scL = mulm(mL, sgnL, p);
                int rem[4], nr = 0;
                for (int c = 0; c < 6; ++c)
                    if (c != c0 && c != c1) rem[nr++] = c;
                static const int pairs[6][4] = {
                    {0, 1, 2, 3}, {0, 2, 1, 3}, {0, 3, 1, 2},
                    {1, 2, 0, 3}, {1, 3, 0, 2}, {2, 3, 0, 1}};
                static const int psgn[6] = {1, -1, 1, 1, -1, 1};
                Poly6 sub4;
                for (int pi = 0; pi < 6; ++pi) {
                    int a = rem[pairs[pi][0]], b = rem[pairs[pi][1]];
                    int c = rem[pairs[pi][2]], d = rem[pairs[pi][3]];
                    const Poly6& M1 = minQG[std::min(a, b)][std::max(a, b)];
                    const Poly6& M2 = minGG[std::min(c, d)][std::max(c, d)];
                    if (M1.empty() || M2.empty()) continue;
                    poly_add_scaled(sub4, poly_mul(M1, M2, p), psgn[pi], p);
                }
                poly_add_scaled(det6, sub4, scL, p);
            }
        K.detjac_terms = int(det6.size());
        K.detjac_nonzero = !det6.empty();
        // report the 28 V_0 coordinates (meaningful only in x coordinates, but
        // recorded here for the Fourier presentation as a fingerprint)
        auto m12 = gen_monomials(6, 12);
        for (const auto& a : m12) {
            int r = a[0] % 6;
            bool allsame = true;
            for (int i = 1; i < 6; ++i)
                if (a[i] % 6 != r) { allsame = false; break; }
            if (!allsame) continue;
            Mon6 key{};
            for (int i = 0; i < 6; ++i) key[i] = a[i];
            auto it = det6.find(key);
            K.detjac_v0.push_back(it == det6.end() ? 0 : it->second);
        }
    }
    return K;
}

// ---------------------------------------------------------------------------
static std::string json_int_array(const std::vector<int>& v) {
    std::ostringstream os;
    os << "[";
    for (size_t i = 0; i < v.size(); ++i) os << v[i] << (i + 1 < v.size() ? "," : "");
    os << "]";
    return os.str();
}

int main(int argc, char** argv) {
    std::ios::sync_with_stdio(false);
    std::string out_path = "data/t3_psi53_qlmf.json";
    int nthreads = int(std::max(1u, std::thread::hardware_concurrency()));
    std::vector<int> primes = {11, 31, 41, 61, 71, 101, 131};
    int six_psi = 10;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--out" && i + 1 < argc) out_path = argv[++i];
        else if (a == "--threads" && i + 1 < argc) nthreads = std::max(1, atoi(argv[++i]));
        else if (a == "--primes" && i + 1 < argc) {
            primes.clear();
            std::string s = argv[++i];
            std::stringstream ss(s);
            std::string tok;
            while (std::getline(ss, tok, ',')) if (!tok.empty()) primes.push_back(atoi(tok.c_str()));
        }
    }

    auto t_start = std::chrono::steady_clock::now();
    std::ostringstream J;
    J << "{\n  \"tool\": \"t3_psi53_qlmf\",\n";
    J << "  \"threads\": " << nthreads << ",\n";
    J << "  \"six_psi\": " << six_psi << ",\n";

    bool all_ok = true;

    // 1. Fourier construction and cross-check
    J << "  \"fourier_cross_check\": [";
    bool first = true;
    for (int p : primes) {
        auto F = build_F_fourier(p, six_psi);
        std::string msg;
        bool ok = cross_check_fourier(F, p, six_psi, msg);
        if (!ok) all_ok = false;
        J << (first ? "" : ", ") << "{\"p\": " << p << ", \"n_terms\": " << F.size()
          << ", \"ok\": " << (ok ? "true" : "false") << ", \"msg\": \"" << msg << "\"}";
        first = false;
    }
    J << "],\n";

    // 2. lambda_{5/3}
    J << "  \"lambda_v0\": [";
    first = true;
    std::vector<int> lam_ref;
    for (int p : primes) {
        auto L = compute_lambda_v0(p, six_psi);
        if (L.n_v0 != 28 || L.nullity != 1) all_ok = false;
        J << (first ? "" : ", ") << "{\"p\": " << p << ", \"n_v0\": " << L.n_v0
          << ", \"rank\": " << L.rank << ", \"nullity\": " << L.nullity
          << ", \"lambda\": " << json_int_array(L.lambda) << "}";
        first = false;
    }
    J << "],\n";

    // 3. family searches
    auto fams = build_families();
    J << "  \"families\": [";
    first = true;
    for (const auto& f : fams) {
        J << (first ? "" : ", ") << "{\"name\": \"" << f.name << "\", \"ideal\": \"" << f.ideal
          << "\", \"q_weight\": " << f.q_weight << "}";
        first = false;
    }
    J << "],\n";

    J << "  \"search_F53\": [";
    first = true;
    for (int p : primes) {
        auto F = build_F_fourier(p, six_psi);
        for (const auto& f : fams) {
            long long cands = 0;
            auto sols = search_family(F, f, p, nthreads, cands);
            if (!sols.empty()) all_ok = false;  // expected: none
            J << (first ? "" : ",\n    ") << "{\"p\": " << p << ", \"family\": \"" << f.name
              << "\", \"candidates\": " << cands << ", \"solutions\": " << sols.size() << "}";
            first = false;
        }
    }
    J << "],\n";

    // 4. planted controls
    struct CtrlSpec { std::string fam; int A2, B2, C2, s; };
    std::vector<CtrlSpec> ctrls = {
        {"C", 0, 7, 0, -1},
        {"A14", 1, 0, 1, -1},
        {"A23", 2, 3, 5, -1},
        {"B1_t_nonzero", 0, 3, 0, 2},
        {"B4_t_zero", 0, 9, 0, -1},
    };
    J << "  \"planted_controls\": [";
    first = true;
    for (int p : {61, 131}) {
        auto F = build_F_fourier(p, six_psi);
        for (const auto& cs : ctrls) {
            const Family* fp = nullptr;
            for (const auto& f : fams)
                if (f.name == cs.fam) fp = &f;
            if (!fp) continue;
            bool ok = false;
            int sv = cs.s < 0 ? 0 : cs.s;
            auto Fc = plant_control(F, *fp, p, cs.A2, cs.B2, cs.C2, sv, ok);
            long long cands = 0;
            auto sols = search_family(Fc, *fp, p, nthreads, cands);
            bool found = false;
            for (const auto& so : sols) {
                bool match = true;
                if (fp->rst_is_binary) {
                    if (so.q20 != ((cs.A2 % p) + p) % p) match = false;
                    if (so.q11 != ((cs.B2 % p) + p) % p) match = false;
                    if (so.q02 != ((cs.C2 % p) + p) % p) match = false;
                } else {
                    if (so.c != ((cs.B2 % p) + p) % p) match = false;
                }
                if (fp->has_s_param && so.s != sv) match = false;
                if (match) found = true;
            }
            if (!ok || !found) all_ok = false;
            J << (first ? "" : ",\n    ") << "{\"p\": " << p << ", \"family\": \"" << cs.fam
              << "\", \"planted\": [" << cs.A2 << "," << cs.B2 << "," << cs.C2 << "," << cs.s
              << "], \"control_built\": " << (ok ? "true" : "false")
              << ", \"solutions_found\": " << sols.size()
              << ", \"planted_recovered\": " << (found ? "true" : "false") << "}";
            first = false;
        }
    }
    J << "],\n";

    // 5. Koszul matrix factorization on a planted family C control
    {
        int p = 61;
        auto F = build_F_fourier(p, six_psi);
        const Family* fC = nullptr;
        for (const auto& f : fams)
            if (f.name == "C") fC = &f;
        bool ok = false;
        int a_plant = 7;
        auto Fc = plant_control(F, *fC, p, 0, a_plant, 0, 0, ok);
        // q = a u_1 u_4 + u_2 u_3 in ambient coordinates
        Poly6 q;
        {
            Mon6 m14{}, m23{};
            m14[2] = 1; m14[5] = 1;  // u_1 u_4
            m23[3] = 1; m23[4] = 1;  // u_2 u_3
            q[m14] = ((a_plant % p) + p) % p;
            q[m23] = 1 % p;
        }
        auto K = build_koszul(Fc, 0, 1, q, p);  // f1 = x_5, f2 = u_0
        if (!ok || !K.division_exact || !K.mf_verified || !K.detjac_nonzero) all_ok = false;
        J << "  \"koszul_mf_control\": {\"p\": " << p << ", \"family\": \"C\", \"a_plant\": " << a_plant
          << ", \"control_built\": " << (ok ? "true" : "false")
          << ", \"f_degrees\": [1,1,2], \"g_degrees\": [5,5,4]"
          << ", \"division_exact\": " << (K.division_exact ? "true" : "false")
          << ", \"AB_equals_BA_equals_F_I4\": " << (K.mf_verified ? "true" : "false")
          << ", \"g1_terms\": " << K.g1.size() << ", \"g2_terms\": " << K.g2.size()
          << ", \"g3_terms\": " << K.g3.size()
          << ", \"detjac_terms\": " << K.detjac_terms
          << ", \"detjac_nonzero\": " << (K.detjac_nonzero ? "true" : "false")
          << ", \"detjac_v0_coords_fourier\": " << json_int_array(K.detjac_v0) << "},\n";
    }

    double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    J << "  \"elapsed_sec\": " << el << ",\n";
    J << "  \"all_checks_pass\": " << (all_ok ? "true" : "false") << "\n}\n";

    std::ofstream fo(out_path);
    fo << J.str();
    fo.close();
    std::cout << "{\"out\": \"" << out_path << "\", \"all_checks_pass\": " << (all_ok ? "true" : "false")
              << ", \"elapsed_sec\": " << el << "}\n";
    return all_ok ? 0 : 1;
}

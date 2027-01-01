// Production C++20 Exact Verifier for Frontier 2(a):
// 3-Shell Primitive E_8 (|v|^2 in {2,4,6}, 4,560 rays, |G| = 11,520) Global Levels 0..4 Self-Dual LP!
// Performs:
//   1. Complete zero-shortcut exact __int128 orbit census (5 / 170 / 2,329 / 2,370) and monotone self-dual
//      Level 2 <-> 3 <-> 4 pruning to exact fixed point (5 / 71 / 344 / 683).
//   2. Positive Control 1: L0..L2 on 5 / 71 (CONSISTENT=TRUE, P_1=40, P_2=460).
//   3. Positive Control 2: L0..L3 on ALL 170 L2 + ALL 2,329 L3 unpruned (CONSISTENT=TRUE, P_1=40, P_2=460, P_3=2008).
//   4. Global Exact Inconsistency on 5 / 71 / 344 / 683 across L0..L3, L0..L4 (no self-duality), and L0..L4 (self-dual)
//      modulo BOTH 1000000009 and 1000000007.
//   5. Exact __int128 rational active matrix export for independent zero-prime unbounded-integer Farkas verification in Python.
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <queue>
#include <set>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <vector>
using namespace std;

using i128 = __int128;
using Vec8 = array<long long, 8>;
using Mat8 = array<Vec8, 8>;

static constexpr uint64_t MOD1 = 1000000009ULL;
static constexpr uint64_t MOD2 = 1000000007ULL;

inline long long dot8(const Vec8& a, const Vec8& b) {
    long long s = 0; for (int i = 0; i < 8; ++i) s += a[i] * b[i]; return s;
}
inline Vec8 act8(const Mat8& M, const Vec8& v) {
    Vec8 r{}; for (int i = 0; i < 8; ++i) { long long s = 0; for (int j = 0; j < 8; ++j) s += M[i][j] * v[j]; r[i] = s; } return r;
}
Mat8 mul8(const Mat8& A, const Mat8& B) {
    Mat8 C{}; for (int i = 0; i < 8; ++i) for (int j = 0; j < 8; ++j) { long long s = 0; for (int k = 0; k < 8; ++k) s += A[i][k] * B[k][j]; C[i][j] = s; } return C;
}
Mat8 tr8(const Mat8& A) {
    Mat8 B{}; for (int i = 0; i < 8; ++i) for (int j = 0; j < 8; ++j) B[i][j] = A[j][i]; return B;
}
Mat8 add8(const Mat8& A, const Mat8& B) {
    Mat8 C{}; for (int i = 0; i < 8; ++i) for (int j = 0; j < 8; ++j) C[i][j] = A[i][j] + B[i][j]; return C;
}
Mat8 word8(const string& s) {
    vector<vector<long long>> a = {{1}};
    for (char c : s) {
        int b[2][2];
        if (c == 'I') { b[0][0]=1; b[0][1]=0; b[1][0]=0; b[1][1]=1; }
        else if (c == 'X') { b[0][0]=0; b[0][1]=1; b[1][0]=1; b[1][1]=0; }
        else if (c == 'Z') { b[0][0]=1; b[0][1]=0; b[1][0]=0; b[1][1]=-1; }
        else { b[0][0]=0; b[0][1]=1; b[1][0]=-1; b[1][1]=0; }
        int n = (int)a.size(); vector<vector<long long>> na(2*n, vector<long long>(2*n));
        for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j)
            for (int r = 0; r < 2; ++r) for (int t = 0; t < 2; ++t) na[2*i+r][2*j+t] = a[i][j] * b[r][t];
        a = std::move(na);
    }
    Mat8 M{}; for (int i = 0; i < 8; ++i) for (int j = 0; j < 8; ++j) M[i][j] = a[i][j]; return M;
}
i128 abs128(i128 x) { return x < 0 ? -x : x; }
i128 gcd128(i128 a, i128 b) { a = abs128(a); b = abs128(b); while (b) { i128 t = a % b; a = b; b = t; } return a; }
template <size_t N>
bool primitive_i128(array<i128, N>& v) {
    i128 g = 0; for (size_t i = 0; i < N; ++i) g = gcd128(g, v[i]);
    if (g == 0) return false;
    for (size_t i = 0; i < N; ++i) if (v[i] != 0) { if (v[i] < 0) g = -g; break; }
    for (size_t i = 0; i < N; ++i) v[i] /= g; return true;
}
bool primitive8(Vec8& v) {
    long long g = 0; for (int i = 0; i < 8; ++i) g = std::gcd(g, std::abs(v[i]));
    if (g == 0) return false;
    for (int i = 0; i < 8; ++i) if (v[i] != 0) { if (v[i] < 0) g = -g; break; }
    for (int i = 0; i < 8; ++i) v[i] /= g; return true;
}
Mat8 canon_mat(Mat8 M) {
    long long g = 0; for (int i = 0; i < 8; ++i) for (int j = 0; j < 8; ++j) g = std::gcd(g, std::abs(M[i][j]));
    long long sgn = 1;
    for (int i = 0; i < 8; ++i) { bool br = false; for (int j = 0; j < 8; ++j) if (M[i][j] != 0) { if (M[i][j] < 0) sgn = -1; br = true; break; } if (br) break; }
    for (int i = 0; i < 8; ++i) for (int j = 0; j < 8; ++j) M[i][j] = sgn * (M[i][j] / g);
    return M;
}
struct Frac {
    i128 n, d;
    Frac(i128 num = 0, i128 den = 1) {
        if (den < 0) { num = -num; den = -den; }
        i128 g = gcd128(num, den); n = g ? num/g : 0; d = g ? den/g : 1;
        assert(abs128(n) < ((i128)1 << 112) && d < ((i128)1 << 112));
    }
    Frac operator+(const Frac& o) const { return Frac(n*o.d + o.n*d, d*o.d); }
    Frac operator-(const Frac& o) const { return Frac(n*o.d - o.n*d, d*o.d); }
    Frac operator*(const Frac& o) const { return Frac(n*o.n, d*o.d); }
    Frac operator/(const Frac& o) const { return Frac(n*o.d, d*o.n); }
};
string to_str128(i128 x) {
    if (x == 0) return "0";
    bool neg = x < 0; if (neg) x = -x;
    string s; while (x) { s.push_back('0' + (int)(x % 10)); x /= 10; }
    if (neg) s.push_back('-');
    reverse(s.begin(), s.end()); return s;
}
uint64_t powmod(uint64_t a, uint64_t e, uint64_t mod) {
    uint64_t r = 1; a %= mod; while (e) { if (e & 1) r = (__uint128_t)r*a%mod; a = (__uint128_t)a*a%mod; e >>= 1; } return r;
}
inline uint64_t mod128(i128 x, uint64_t mod) { i128 r = x % (i128)mod; return (uint64_t)(r < 0 ? r + (i128)mod : r); }
inline uint64_t frac_mod(const Frac& f, uint64_t mod) { return (__uint128_t)mod128(f.n, mod) * powmod(mod128(f.d, mod), mod - 2, mod) % mod; }
inline uint64_t addm(uint64_t a, uint64_t b, uint64_t mod) { uint64_t s = a + b; return s >= mod ? s - mod : s; }
inline uint64_t subm(uint64_t a, uint64_t b, uint64_t mod) { return a >= b ? a - b : a + mod - b; }
inline uint64_t mulm(uint64_t a, uint64_t b, uint64_t mod) { return (__uint128_t)a * b % mod; }

struct Mat8Hash { size_t operator()(const Mat8& M) const { size_t h = 0; for (int i = 0; i < 8; ++i) for (int j = 0; j < 8; ++j) h ^= hash<long long>{}(M[i][j]) + 0x9e3779b97f4a7c15ULL + (h<<6) + (h>>2); return h; } };
struct Vec8Hash { size_t operator()(const Vec8& v) const { size_t h = 0; for (auto x : v) h ^= hash<long long>{}(x) + 0x9e3779b97f4a7c15ULL + (h<<6) + (h>>2); return h; } };
struct VecIntHash { size_t operator()(const vector<int>& v) const { size_t h = v.size(); for (int x : v) h ^= (size_t)x + 0x9e3779b97f4a7c15ULL + (h<<6) + (h>>2); return h; } };
template <size_t N>
struct Arr128Hash { size_t operator()(const array<i128, N>& v) const { size_t h = 0; for (auto x : v) h ^= (size_t)(uint64_t)x + 0x9e3779b97f4a7c15ULL + (h<<6) + (h>>2); return h; } };

bool spans_rhs_mod(const vector<vector<uint64_t>>& base, const vector<vector<uint64_t>>& rhs, int ncols, uint64_t mod) {
    vector<vector<uint64_t>> piv(ncols);
    auto insert = [&](vector<uint64_t> v, bool do_insert) -> bool {
        for (int c = 0; c < ncols; ++c) {
            if (v[c] == 0) continue;
            if (piv[c].empty()) {
                if (!do_insert) return false;
                uint64_t iv = powmod(v[c], mod - 2, mod);
                for (int j = c; j < ncols; ++j) v[j] = (__uint128_t)v[j]*iv%mod;
                piv[c] = std::move(v); return true;
            } else {
                uint64_t f = v[c]; const auto& p = piv[c];
                for (int j = c; j < ncols; ++j) { uint64_t sub = (__uint128_t)f*p[j]%mod; v[j] = v[j] >= sub ? v[j]-sub : v[j]+mod-sub; }
            }
        }
        return true;
    };
    for (const auto& r : base) insert(r, true);
    for (const auto& r : rhs) if (!insert(r, false)) return false;
    return true;
}
vector<uint64_t> sym_vec_mod(const vector<i128>& v, uint64_t mod) {
    int n = (int)v.size(); vector<uint64_t> out; out.reserve(n*(n+1)/2);
    for (int j = 0; j < n; ++j) { uint64_t vj = mod128(v[j], mod); for (int i = 0; i <= j; ++i) out.push_back((__uint128_t)mod128(v[i], mod)*vj%mod); }
    return out;
}
vector<vector<uint64_t>> compressed_C_mod(const vector<Vec8>& U, const array<Mat8, 5>& C5, uint64_t mod) {
    int k = (int)U.size(); vector<vector<uint64_t>> out; out.reserve(5);
    for (int c = 0; c < 5; ++c) {
        vector<uint64_t> row; row.reserve(k*(k+1)/2);
        for (int j = 0; j < k; ++j) {
            Vec8 cy = act8(C5[c], U[j]);
            for (int i = 0; i <= j; ++i) { i128 s = 0; for (int t = 0; t < 8; ++t) s += (i128)cy[t]*U[i][t]; row.push_back(mod128(s, mod)); }
        }
        out.push_back(std::move(row));
    }
    return out;
}
vector<Vec8> int_orth_basis(const vector<Vec8>& vecs) {
    vector<array<Frac, 8>> B;
    for (const auto& v : vecs) {
        array<Frac, 8> w; for (int i = 0; i < 8; ++i) w[i] = Frac(v[i]);
        for (const auto& b : B) { Frac nb(0), dp(0); for (int i = 0; i < 8; ++i) { nb=nb+b[i]*b[i]; dp=dp+w[i]*b[i]; } Frac f = dp/nb; for (int i = 0; i < 8; ++i) w[i] = w[i] - f*b[i]; }
        bool nz = false; for (int i = 0; i < 8; ++i) if (w[i].n != 0) nz = true; if (nz) B.push_back(w);
    }
    vector<Vec8> out;
    for (const auto& b : B) {
        i128 lcm = 1; for (int i = 0; i < 8; ++i) lcm = lcm / gcd128(lcm, b[i].d) * b[i].d;
        Vec8 r{}; for (int i = 0; i < 8; ++i) r[i] = (long long)(b[i].n * (lcm / b[i].d));
        primitive8(r); out.push_back(r);
    }
    return out;
}
Mat8 perp_projector_int(const vector<Vec8>& orthB) {
    array<array<Frac, 8>, 8> P{}; for (int i = 0; i < 8; ++i) P[i][i] = Frac(1);
    for (const auto& b : orthB) {
        i128 nb = 0; for (int i = 0; i < 8; ++i) nb += (i128)b[i]*b[i];
        for (int i = 0; i < 8; ++i) for (int j = 0; j < 8; ++j) P[i][j] = P[i][j] - Frac((i128)b[i]*b[j], nb);
    }
    i128 lcm = 1; for (int i = 0; i < 8; ++i) for (int j = 0; j < 8; ++j) lcm = lcm / gcd128(lcm, P[i][j].d) * P[i][j].d;
    Mat8 M{}; for (int i = 0; i < 8; ++i) for (int j = 0; j < 8; ++j) M[i][j] = (long long)(P[i][j].n * (lcm / P[i][j].d));
    return M;
}
array<array<Frac, 8>, 8> projector_from_rays(const vector<int>& rays, const vector<Vec8>& A) {
    vector<array<Frac, 8>> B;
    for (int r : rays) {
        array<Frac, 8> w; for (int i = 0; i < 8; ++i) w[i] = Frac(A[r][i]);
        for (const auto& b : B) { Frac nb(0), dp(0); for (int i = 0; i < 8; ++i) { nb=nb+b[i]*b[i]; dp=dp+w[i]*b[i]; } Frac f = dp/nb; for (int i = 0; i < 8; ++i) w[i] = w[i] - f*b[i]; }
        bool nz = false; for (int i = 0; i < 8; ++i) if (w[i].n != 0) nz = true; if (nz) B.push_back(w);
    }
    array<array<Frac, 8>, 8> P{};
    for (const auto& b : B) {
        Frac nb(0); for (int i = 0; i < 8; ++i) nb = nb + b[i]*b[i];
        for (int i = 0; i < 8; ++i) for (int j = 0; j < 8; ++j) P[i][j] = P[i][j] + (b[i]*b[j]) / nb;
    }
    return P;
}
inline array<int, 5> apply_rho(const array<int, 5>& r, const array<int, 5>& b) {
    array<int, 5> out{};
    for (int a = 0; a < 5; ++a) { int val = r[a], dest = std::abs(val) - 1, sgn = val > 0 ? 1 : -1; out[dest] += sgn * b[a]; }
    return out;
}

struct SubspaceData {
    vector<int> rays; int size, dim, dual_id;
    array<Frac, 36> P_q; array<Frac, 180> PCP_q, QCQ_q;
    array<array<uint64_t, 36>, 2> P_mod;
    array<array<uint64_t, 180>, 2> PCP_mod, QCQ_mod;
    vector<int> stab;
};

int main(int argc, char** argv) {
    string cert_path = (argc >= 2) ? argv[1] : "";
    string raw_dump_path = (argc >= 3) ? argv[2] : "";
    string json_out_path = (argc >= 4) ? argv[3] : "";
    auto t0 = chrono::steady_clock::now();

    Mat8 I8{}; for (int i = 0; i < 8; ++i) I8[i][i] = 1;
    array<Mat8, 5> C5 = {word8("XII"), word8("ZII"), word8("JJI"), word8("JXJ"), word8("JZJ")};
    array<Mat8, 3> H3 = {word8("IIJ"), word8("IJX"), word8("IJZ")};
    vector<Mat8> s_ops; for (int i = 0; i < 5; ++i) for (int j = i+1; j < 5; ++j) s_ops.push_back(add8(I8, mul8(C5[i], C5[j])));
    vector<Mat8> L; for (auto& m : H3) L.push_back(canon_mat(m)); for (auto& m : C5) L.push_back(canon_mat(m));
    L.push_back(canon_mat(add8(add8(I8, H3[0]), add8(H3[1], H3[2]))));
    for (size_t i = 1; i < s_ops.size(); ++i) L.push_back(canon_mat(mul8(s_ops[0], s_ops[i])));

    unordered_set<Mat8, Mat8Hash> Gset; Gset.reserve(30000); vector<Mat8> G; G.reserve(11520);
    Mat8 id = canon_mat(I8); Gset.insert(id); G.push_back(id);
    for (size_t idx = 0; idx < G.size(); ++idx) {
        Mat8 cur = G[idx];
        for (const auto& gen : L) { Mat8 nxt = canon_mat(mul8(gen, cur)); if (Gset.insert(nxt).second) G.push_back(nxt); }
    }
    int NG = (int)G.size(); assert(NG == 11520);
    vector<long long> G_h(NG); for (int gid = 0; gid < NG; ++gid) G_h[gid] = dot8(G[gid][0], G[gid][0]);
    vector<array<int, 5>> rho(NG);
    for (int gid = 0; gid < NG; ++gid) {
        const auto& g = G[gid]; long long h = G_h[gid]; Mat8 gT = tr8(g);
        for (int a = 0; a < 5; ++a) {
            Mat8 u = mul8(mul8(g, C5[a]), gT); int found = 0;
            for (int b = 0; b < 5; ++b) {
                bool pos = true, neg = true;
                for (int i = 0; i < 8 && (pos || neg); ++i) for (int j = 0; j < 8; ++j) {
                    if (u[i][j] != h*C5[b][i][j]) pos = false; if (u[i][j] != -h*C5[b][i][j]) neg = false;
                }
                if (pos) { found = +(b+1); break; } if (neg) { found = -(b+1); break; }
            }
            assert(found != 0); rho[gid][a] = found;
        }
    }
    unordered_map<Mat8, int, Mat8Hash> G_idx; for (int gid = 0; gid < NG; ++gid) G_idx[G[gid]] = gid;
    vector<int> G_inv(NG); for (int gid = 0; gid < NG; ++gid) G_inv[gid] = G_idx.at(canon_mat(tr8(G[gid])));

    vector<Vec8> A;
    auto extend = [&](auto&& self, Vec8& u, int idx, bool any_nz, int parity, int rem) -> void {
        if (idx == 8) { if (any_nz) { long long s = 0; for (auto x : u) s += x; if (((s%4)+4)%4 == 0) A.push_back(u); } return; }
        int t = (int)sqrt((double)rem);
        for (int a = any_nz ? -t : 0; a <= t; ++a)
            if (((a%2)+2)%2 == parity) { u[idx] = a; self(self, u, idx+1, any_nz || (a!=0), parity, rem - a*a); }
    };
    Vec8 tmp{}; extend(extend, tmp, 0, false, 0, 24); extend(extend, tmp, 0, false, 1, 24);
    sort(A.begin(), A.end(), [](const Vec8& a, const Vec8& b) { auto na = dot8(a,a), nb = dot8(b,b); return na != nb ? na < nb : a < b; });
    int NR = (int)A.size(); assert(NR == 4560);
    unordered_map<Vec8, int, Vec8Hash> tab_v; for (int i = 0; i < NR; ++i) { Vec8 p = A[i]; primitive8(p); tab_v[p] = i; }

    vector<vector<uint16_t>> perm_ray(NG, vector<uint16_t>(NR));
    for (int gid = 0; gid < NG; ++gid) for (int r = 0; r < NR; ++r) { Vec8 v = act8(G[gid], A[r]); primitive8(v); perm_ray[gid][r] = (uint16_t)tab_v.at(v); }
    vector<vector<int>> perms;
    for (const auto& g : L) { vector<int> p(NR); for (int i = 0; i < NR; ++i) { Vec8 v = act8(g, A[i]); primitive8(v); p[i] = tab_v.at(v); } perms.push_back(std::move(p)); }
    auto orb_pair_sz = [&](const vector<vector<int>>& gens, pair<int,int> seed) {
        set<pair<int,int>> fd = {seed}; queue<pair<int,int>> q; q.push(seed);
        while (!q.empty()) { auto cur = q.front(); q.pop(); for (const auto& p : gens) { pair<int,int> nxt = {p[cur.first], p[cur.second]}; if (fd.insert(nxt).second) q.push(nxt); } }
        return fd.size();
    };
    size_t full_sz = orb_pair_sz(perms, {120, 1248});
    vector<vector<int>> chosen;
    for (const auto& p : perms) {
        size_t before = chosen.empty() ? 1 : orb_pair_sz(chosen, {120, 1248});
        chosen.push_back(p);
        if (orb_pair_sz(chosen, {120, 1248}) == before) chosen.pop_back();
        if (orb_pair_sz(chosen, {120, 1248}) == full_sz) break;
    }

    // 1. Ray orbits (5) & Plane orbits (170)
    vector<int> ray_lbl(NR, -1), ray_reps, ray_sizes;
    for (int i = 0; i < NR; ++i) {
        if (ray_lbl[i] != -1) continue;
        int k = (int)ray_reps.size(); ray_reps.push_back(i); int cnt = 0;
        for (int gid = 0; gid < NG; ++gid) { int v = perm_ray[gid][i]; if (ray_lbl[v] == -1) { ray_lbl[v] = k; ++cnt; } }
        ray_sizes.push_back(cnt);
    }
    assert(ray_reps.size() == 5);

    unordered_map<vector<int>, int, VecIntHash> seen2; seen2.reserve(2000000);
    vector<vector<int>> reps2; vector<int> sizes2;
    for (int i : ray_reps) {
        Vec8 a = A[i]; long long ni = dot8(a, a);
        unordered_map<Vec8, vector<int>, Vec8Hash> by_dir;
        for (int j = 0; j < NR; ++j) {
            if (j == i) continue;
            long long t = dot8(a, A[j]); Vec8 d{}; for (int c = 0; c < 8; ++c) d[c] = ni*A[j][c] - t*a[c];
            primitive8(d); by_dir[d].push_back(j);
        }
        for (auto& kv : by_dir) {
            vector<int> q = kv.second; q.push_back(i); sort(q.begin(), q.end());
            if (q.size() == 2) { bool bad = false; for (int c = 0; c < 5; ++c) if (dot8(A[q[0]], act8(C5[c], A[q[1]])) != 0) { bad = true; break; } if (bad) continue; }
            if (seen2.find(q) != seen2.end()) continue;
            int k = (int)reps2.size(); vector<vector<int>> it = {q}; seen2[q] = k;
            for (size_t idx = 0; idx < it.size(); ++idx) {
                const auto cur = it[idx];
                for (const auto& p : chosen) { vector<int> v(cur.size()); for (size_t t = 0; t < cur.size(); ++t) v[t] = p[cur[t]]; sort(v.begin(), v.end()); if (seen2.find(v) == seen2.end()) { seen2[v] = k; it.push_back(std::move(v)); } }
            }
            reps2.push_back(q); sizes2.push_back((int)it.size());
        }
    }
    assert(reps2.size() == 170);

    // 2. Exact __int128 Level 3 orbits (2,329) & Level 2 <-> 3 incidence
    unordered_map<vector<int>, int, VecIntHash> seen3; seen3.reserve(4000000);
    vector<vector<int>> reps3; vector<int> sizes3; vector<vector<Vec8>> basis3_reps;
    vector<vector<pair<int, array<vector<uint64_t>, 2>>>> l3_in;
    vector<array<vector<vector<uint64_t>>, 2>> l3_rhs_in;
    vector<vector<pair<int, array<vector<uint64_t>, 2>>>> l2_out(170);
    vector<array<vector<vector<uint64_t>>, 2>> l2_rhs_out(170);

    auto build_3space_in = [&](const vector<Vec8>& B3, const vector<int>& S_V,
                               vector<pair<int, array<vector<uint64_t>, 2>>>& cols_out,
                               array<vector<vector<uint64_t>>, 2>& rhs_out) -> bool {
        cols_out.clear();
        array<i128, 3> norms = {dot8(B3[0], B3[0]), dot8(B3[1], B3[1]), dot8(B3[2], B3[2])};
        int nv = (int)S_V.size(); vector<array<i128, 3>> coords(nv);
        for (int i = 0; i < nv; ++i) for (int c = 0; c < 3; ++c) coords[i][c] = dot8(B3[c], A[S_V[i]]);
        unordered_map<array<i128, 3>, vector<int>, Arr128Hash<3>> buckets;
        for (int i = 0; i < nv; ++i) for (int j = i+1; j < nv; ++j) {
            array<i128, 3> n3 = {coords[i][1]*coords[j][2]-coords[i][2]*coords[j][1], coords[i][2]*coords[j][0]-coords[i][0]*coords[j][2], coords[i][0]*coords[j][1]-coords[i][1]*coords[j][0]};
            if (!primitive_i128(n3)) continue;
            auto& b = buckets[n3]; b.push_back(S_V[i]); b.push_back(S_V[j]);
        }
        vector<vector<uint64_t>> c1, c2;
        for (auto& kv : buckets) {
            auto& v = kv.second; sort(v.begin(), v.end()); v.erase(unique(v.begin(), v.end()), v.end());
            auto it2 = seen2.find(v);
            if (it2 != seen2.end()) {
                vector<i128> cov = {kv.first[0]*norms[0], kv.first[1]*norms[1], kv.first[2]*norms[2]};
                auto s1 = sym_vec_mod(cov, MOD1), s2 = sym_vec_mod(cov, MOD2);
                c1.push_back(s1); c2.push_back(s2);
                cols_out.push_back({it2->second, {std::move(s1), std::move(s2)}});
            }
        }
        if (c1.size() < 3) return false;
        rhs_out[0] = compressed_C_mod(B3, C5, MOD1); rhs_out[1] = compressed_C_mod(B3, C5, MOD2);
        bool ok1 = spans_rhs_mod(c1, rhs_out[0], 6, MOD1), ok2 = spans_rhs_mod(c2, rhs_out[1], 6, MOD2);
        assert(ok1 == ok2); return ok1;
    };

    for (int orb2 = 0; orb2 < 170; ++orb2) {
        const auto& P = reps2[orb2];
        vector<Vec8> B2 = int_orth_basis({A[P[0]], A[P[1]]});
        Mat8 Vp = perp_projector_int(B2);
        vector<Vec8> Vp_rows(Vp.begin(), Vp.end());
        l2_rhs_out[orb2][0] = compressed_C_mod(Vp_rows, C5, MOD1);
        l2_rhs_out[orb2][1] = compressed_C_mod(Vp_rows, C5, MOD2);
        unordered_map<Vec8, vector<int>, Vec8Hash> by_dir;
        for (int j = 0; j < NR; ++j) { Vec8 z = act8(Vp, A[j]); if (primitive8(z)) by_dir[z].push_back(j); }
        for (auto& kv : by_dir) {
            vector<int> S_V = kv.second; S_V.insert(S_V.end(), P.begin(), P.end()); sort(S_V.begin(), S_V.end());
            int k3 = -1; auto it3 = seen3.find(S_V);
            if (it3 != seen3.end()) k3 = it3->second;
            else {
                vector<Vec8> B3 = B2; B3.push_back(kv.first);
                vector<pair<int, array<vector<uint64_t>, 2>>> cols; array<vector<vector<uint64_t>>, 2> rhs3;
                if (!build_3space_in(B3, S_V, cols, rhs3)) continue;
                k3 = (int)reps3.size(); vector<vector<int>> it = {S_V}; seen3[S_V] = k3;
                for (size_t idx = 0; idx < it.size(); ++idx) {
                    const auto cur = it[idx];
                    for (const auto& p : chosen) { vector<int> v(cur.size()); for (size_t t = 0; t < cur.size(); ++t) v[t] = p[cur[t]]; sort(v.begin(), v.end()); if (seen3.find(v) == seen3.end()) { seen3[v] = k3; it.push_back(std::move(v)); } }
                }
                reps3.push_back(S_V); sizes3.push_back((int)it.size()); basis3_reps.push_back(B3);
                l3_in.push_back(std::move(cols)); l3_rhs_in.push_back(std::move(rhs3));
            }
            vector<i128> z128(kv.first.begin(), kv.first.end());
            l2_out[orb2].push_back({k3, {sym_vec_mod(z128, MOD1), sym_vec_mod(z128, MOD2)}});
        }
    }
    int N3 = (int)reps3.size(); assert(N3 == 2329);

    // 3. Exact __int128, ZERO-SHORTCUT Level 4 self-dual orbits (2,370)
    auto det3 = [](i128 a[3][3]) -> i128 {
        return a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1]) - a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0]) + a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0]);
    };
    auto build_4space_in = [&](const vector<Vec8>& B4, const vector<int>& S_U,
                               vector<pair<int, array<vector<uint64_t>, 2>>>& out_cols,
                               array<vector<vector<uint64_t>>, 2>& rhs_out) -> bool {
        out_cols.clear(); int nu = (int)S_U.size(); if (nu < 4) return false;
        array<i128, 4> norms; for (int c = 0; c < 4; ++c) norms[c] = dot8(B4[c], B4[c]);
        vector<array<i128, 4>> coords(nu);
        for (int i = 0; i < nu; ++i) for (int c = 0; c < 4; ++c) coords[i][c] = dot8(B4[c], A[S_U[i]]);
        unordered_map<array<i128, 6>, vector<int>, Arr128Hash<6>> pl_buckets;
        vector<tuple<int,int,array<i128, 6>>> pl_reps;
        for (int i = 0; i < nu; ++i) for (int j = i+1; j < nu; ++j) {
            array<i128, 6> pl = {
                coords[i][0]*coords[j][1]-coords[i][1]*coords[j][0], coords[i][0]*coords[j][2]-coords[i][2]*coords[j][0],
                coords[i][0]*coords[j][3]-coords[i][3]*coords[j][0], coords[i][1]*coords[j][2]-coords[i][2]*coords[j][1],
                coords[i][1]*coords[j][3]-coords[i][3]*coords[j][1], coords[i][2]*coords[j][3]-coords[i][3]*coords[j][2]
            };
            if (!primitive_i128(pl)) continue;
            auto& b = pl_buckets[pl]; if (b.empty()) pl_reps.push_back({i, j, pl});
            b.push_back(S_U[i]); b.push_back(S_U[j]);
        }
        vector<pair<int,int>> valid_pls;
        for (auto& t : pl_reps) {
            auto& v = pl_buckets[get<2>(t)]; sort(v.begin(), v.end()); v.erase(unique(v.begin(), v.end()), v.end());
            if (seen2.find(v) != seen2.end()) valid_pls.push_back({get<0>(t), get<1>(t)});
        }
        unordered_set<array<i128, 4>, Arr128Hash<4>> seen_n4;
        vector<vector<uint64_t>> c1, c2;
        for (auto [i, j] : valid_pls) {
            for (int k = 0; k < nu; ++k) {
                if (k == i || k == j) continue;
                array<i128, 4> n4;
                for (int r = 0; r < 4; ++r) {
                    i128 m[3][3]; int col = 0;
                    for (int c = 0; c < 4; ++c) if (c != r) { m[0][col]=coords[i][c]; m[1][col]=coords[j][c]; m[2][col]=coords[k][c]; ++col; }
                    n4[r] = ((r & 1) ? -1 : 1) * det3(m);
                }
                if (!primitive_i128(n4) || !seen_n4.insert(n4).second) continue;
                vector<int> sv;
                for (int x = 0; x < nu; ++x)
                    if (n4[0]*coords[x][0]+n4[1]*coords[x][1]+n4[2]*coords[x][2]+n4[3]*coords[x][3] == 0) sv.push_back(S_U[x]);
                auto it3 = seen3.find(sv);
                if (it3 != seen3.end()) {
                    vector<i128> cov = {n4[0]*norms[0], n4[1]*norms[1], n4[2]*norms[2], n4[3]*norms[3]};
                    auto s1 = sym_vec_mod(cov, MOD1), s2 = sym_vec_mod(cov, MOD2);
                    c1.push_back(s1); c2.push_back(s2);
                    out_cols.push_back({it3->second, {std::move(s1), std::move(s2)}});
                }
            }
        }
        if (c1.size() < 4) return false;
        rhs_out[0] = compressed_C_mod(B4, C5, MOD1); rhs_out[1] = compressed_C_mod(B4, C5, MOD2);
        bool ok1 = spans_rhs_mod(c1, rhs_out[0], 10, MOD1), ok2 = spans_rhs_mod(c2, rhs_out[1], 10, MOD2);
        assert(ok1 == ok2); return ok1;
    };

    unordered_map<vector<int>, int, VecIntHash> seen4_sd; seen4_sd.reserve(30000000);
    unordered_set<vector<int>, VecIntHash> bad4_cache; bad4_cache.reserve(1000000);
    vector<vector<int>> reps4; vector<int> sizes4, dual4;
    vector<vector<pair<int, array<vector<uint64_t>, 2>>>> l4_in;
    vector<array<vector<vector<uint64_t>>, 2>> l4_rhs_in;
    vector<vector<pair<int, array<vector<uint64_t>, 2>>>> l3_out(N3);
    vector<array<vector<vector<uint64_t>>, 2>> l3_rhs_out(N3);

    auto expand_orb4 = [&](const vector<int>& S_U, int id) -> int {
        vector<vector<int>> it = {S_U}; seen4_sd[S_U] = id;
        for (size_t idx = 0; idx < it.size(); ++idx) {
            const auto cur = it[idx];
            for (const auto& p : chosen) { vector<int> v(cur.size()); for (size_t t = 0; t < cur.size(); ++t) v[t] = p[cur[t]]; sort(v.begin(), v.end()); if (seen4_sd.find(v) == seen4_sd.end()) { seen4_sd[v] = id; it.push_back(std::move(v)); } }
        }
        return (int)it.size();
    };

    for (int k3 = 0; k3 < N3; ++k3) {
        const auto& B3 = basis3_reps[k3]; const auto& S_V = reps3[k3];
        Mat8 Vp = perp_projector_int(B3);
        vector<Vec8> Vp_rows(Vp.begin(), Vp.end());
        l3_rhs_out[k3][0] = compressed_C_mod(Vp_rows, C5, MOD1); l3_rhs_out[k3][1] = compressed_C_mod(Vp_rows, C5, MOD2);
        unordered_map<Vec8, vector<int>, Vec8Hash> by_dir;
        for (int j = 0; j < NR; ++j) { Vec8 z = act8(Vp, A[j]); if (primitive8(z)) by_dir[z].push_back(j); }
        for (auto& kv : by_dir) {
            // ZERO-APPROXIMATION EXACT FILTER for |S_U \ S_V| == 1:
            // Any plane in U containing the unique new ray r must be a size-2 plane {r, w} (w in S_V).
            // Forming >= 3 extra admissible 3-spaces through r requires >= 3 rays w in S_V with {r, w} in seen2!
            if (kv.second.size() == 1) {
                int r = kv.second[0], cnt2 = 0;
                for (int w : S_V) {
                    vector<int> pair_rw = {min(r, w), max(r, w)};
                    if (seen2.find(pair_rw) != seen2.end()) { if (++cnt2 >= 3) break; }
                }
                if (cnt2 < 3) continue;
            }
            vector<int> S_U = kv.second; S_U.insert(S_U.end(), S_V.begin(), S_V.end()); sort(S_U.begin(), S_U.end());
            int k4 = -1; auto it4 = seen4_sd.find(S_U);
            if (it4 != seen4_sd.end()) k4 = it4->second;
            else if (bad4_cache.find(S_U) != bad4_cache.end()) continue;
            else {
                vector<Vec8> B4 = B3; B4.push_back(kv.first);
                vector<pair<int, array<vector<uint64_t>, 2>>> cols4, cols4p;
                array<vector<vector<uint64_t>>, 2> rhs4, rhs4p;
                if (!build_4space_in(B4, S_U, cols4, rhs4)) { bad4_cache.insert(S_U); continue; }
                vector<int> S_Up;
                for (int j = 0; j < NR; ++j)
                    if (dot8(B4[0], A[j])==0 && dot8(B4[1], A[j])==0 && dot8(B4[2], A[j])==0 && dot8(B4[3], A[j])==0) S_Up.push_back(j);
                if (S_Up.size() < 4) { bad4_cache.insert(S_U); continue; }
                Mat8 Up_mat = perp_projector_int(B4);
                vector<Vec8> rnz; for (int r = 0; r < 8; ++r) { bool nz = false; for (int c = 0; c < 8; ++c) if (Up_mat[r][c]) nz = true; if (nz) rnz.push_back(Up_mat[r]); }
                vector<Vec8> B4p = int_orth_basis(rnz);
                if (B4p.size() != 4 || !build_4space_in(B4p, S_Up, cols4p, rhs4p)) { bad4_cache.insert(S_U); continue; }
                k4 = (int)reps4.size(); int sz4 = expand_orb4(S_U, k4);
                reps4.push_back(S_U); sizes4.push_back(sz4); l4_in.push_back(std::move(cols4)); l4_rhs_in.push_back(std::move(rhs4));
                if (seen4_sd.find(S_Up) == seen4_sd.end()) {
                    int k4p = (int)reps4.size(); int sz4p = expand_orb4(S_Up, k4p);
                    reps4.push_back(S_Up); sizes4.push_back(sz4p); l4_in.push_back(std::move(cols4p)); l4_rhs_in.push_back(std::move(rhs4p));
                    dual4.push_back(k4p); dual4.push_back(k4);
                } else dual4.push_back(k4);
            }
            if (k4 >= 0) {
                vector<i128> z128(kv.first.begin(), kv.first.end());
                l3_out[k3].push_back({k4, {sym_vec_mod(z128, MOD1), sym_vec_mod(z128, MOD2)}});
            }
        }
    }
    int N4 = (int)reps4.size(); assert(N4 == 2370);
    seen4_sd.clear(); bad4_cache.clear();

    // 4. Iterated monotone self-dual Level 2 <-> 3 <-> 4 pruning
    vector<char> alive2(170, 1), alive3(N3, 1), alive4(N4, 1);
    vector<array<int, 3>> prune_hist = {{170, N3, N4}};
    while (true) {
        int c2 = 0, c3 = 0, c4 = 0;
        vector<char> n_alive3(N3, 0), ok4_one(N4, 0), n_alive4(N4, 0), n_alive2(170, 0);
        for (int k3 = 0; k3 < N3; ++k3) {
            if (!alive3[k3]) continue;
            vector<vector<uint64_t>> mi1, mi2, mo1, mo2;
            for (const auto& kv : l3_in[k3]) if (alive2[kv.first]) { mi1.push_back(kv.second[0]); mi2.push_back(kv.second[1]); }
            if (mi1.size() < 3) continue;
            bool ok1 = spans_rhs_mod(mi1, l3_rhs_in[k3][0], 6, MOD1), ok2 = spans_rhs_mod(mi2, l3_rhs_in[k3][1], 6, MOD2);
            assert(ok1 == ok2); if (!ok1) continue;
            for (const auto& kv : l3_out[k3]) if (alive4[kv.first]) { mo1.push_back(kv.second[0]); mo2.push_back(kv.second[1]); }
            if (mo1.size() < 5) continue;
            ok1 = spans_rhs_mod(mo1, l3_rhs_out[k3][0], 36, MOD1); ok2 = spans_rhs_mod(mo2, l3_rhs_out[k3][1], 36, MOD2);
            assert(ok1 == ok2); if (!ok1) continue;
            n_alive3[k3] = 1; ++c3;
        }
        for (int k4 = 0; k4 < N4; ++k4) {
            if (!alive4[k4]) continue;
            vector<vector<uint64_t>> mi1, mi2;
            for (const auto& kv : l4_in[k4]) if (n_alive3[kv.first]) { mi1.push_back(kv.second[0]); mi2.push_back(kv.second[1]); }
            if (mi1.size() < 4) continue;
            bool ok1 = spans_rhs_mod(mi1, l4_rhs_in[k4][0], 10, MOD1), ok2 = spans_rhs_mod(mi2, l4_rhs_in[k4][1], 10, MOD2);
            assert(ok1 == ok2); if (ok1) ok4_one[k4] = 1;
        }
        for (int k4 = 0; k4 < N4; ++k4) if (ok4_one[k4] && ok4_one[dual4[k4]]) { n_alive4[k4] = 1; ++c4; }
        for (int k2 = 0; k2 < 170; ++k2) {
            if (!alive2[k2]) continue;
            vector<vector<uint64_t>> mo1, mo2;
            for (const auto& kv : l2_out[k2]) if (n_alive3[kv.first]) { mo1.push_back(kv.second[0]); mo2.push_back(kv.second[1]); }
            if (mo1.size() < 6) continue;
            bool ok1 = spans_rhs_mod(mo1, l2_rhs_out[k2][0], 36, MOD1), ok2 = spans_rhs_mod(mo2, l2_rhs_out[k2][1], 36, MOD2);
            assert(ok1 == ok2); if (ok1) { n_alive2[k2] = 1; ++c2; }
        }
        prune_hist.push_back({c2, c3, c4});
        if (c2 == count(alive2.begin(), alive2.end(), 1) && c3 == count(alive3.begin(), alive3.end(), 1) && c4 == count(alive4.begin(), alive4.end(), 1)) break;
        alive2 = n_alive2; alive3 = n_alive3; alive4 = n_alive4;
    }
    vector<int> surv2, surv3, surv4;
    for (int i = 0; i < 170; ++i) if (alive2[i]) surv2.push_back(i);
    for (int i = 0; i < N3; ++i) if (alive3[i]) surv3.push_back(i);
    for (int i = 0; i < N4; ++i) if (alive4[i]) surv4.push_back(i);
    assert(surv2.size() == 71 && surv3.size() == 344 && surv4.size() == 683);
    long long surv2_planes = 0; for (int i : surv2) surv2_planes += sizes2[i];

    // Canonicalize every surviving orbit representative to its lexicographically smallest G-orbit ray-set
    // and sort surv2, surv3, surv4 lexicographically so orbit IDs are 100% hash- and platform-independent!
    auto apply_set_early = [&](int gid, const vector<int>& s) -> vector<int> {
        vector<int> out(s.size()); const auto& pr = perm_ray[gid];
        for (size_t i = 0; i < s.size(); ++i) out[i] = pr[s[i]];
        sort(out.begin(), out.end()); return out;
    };
    auto canon_rep = [&](const vector<int>& s) -> vector<int> {
        vector<int> best = s;
        for (int gid = 0; gid < NG; ++gid) {
            auto img = apply_set_early(gid, s);
            if (img < best) best = std::move(img);
        }
        return best;
    };
    for (int i : surv2) reps2[i] = canon_rep(reps2[i]);
    for (int i : surv3) reps3[i] = canon_rep(reps3[i]);
    for (int i : surv4) reps4[i] = canon_rep(reps4[i]);
    sort(surv2.begin(), surv2.end(), [&](int a, int b) { return reps2[a] < reps2[b]; });
    sort(surv3.begin(), surv3.end(), [&](int a, int b) { return reps3[a] < reps3[b]; });
    sort(surv4.begin(), surv4.end(), [&](int a, int b) { return reps4[a] < reps4[b]; });

    cout << "Stage 1 EXACT __int128 zero-shortcut census & pruning DONE (" << chrono::duration<double>(chrono::steady_clock::now()-t0).count()
         << "s): L2 170->71 (" << surv2_planes << " planes), L3 2329->344, L4_sd 2370->683" << endl;

    if (cert_path == "--dump-canon-orbits" && !raw_dump_path.empty()) {
        ofstream fout(raw_dump_path);
        fout << surv2.size() << " " << surv3.size() << " " << surv4.size() << "\n";
        for (int i : surv2) { fout << "L2 " << i << " " << sizes2[i] << " " << reps2[i].size(); for (int r : reps2[i]) fout << " " << r; fout << "\n"; }
        for (int i : surv3) { fout << "L3 " << i << " " << sizes3[i] << " " << reps3[i].size(); for (int r : reps3[i]) fout << " " << r; fout << "\n"; }
        for (int i : surv4) { fout << "L4 " << i << " " << sizes4[i] << " " << dual4[i] << " " << reps4[i].size(); for (int r : reps4[i]) fout << " " << r; fout << "\n"; }
        fout.close();
        return 0;
    }

    // Helper for G-equivariant bipartite block solver (used for BOTH surviving 5/71/344/683 AND unpruned positive control 5/170/2329!)
    array<uint64_t, 2> MODS = {MOD1, MOD2};
    vector<pair<int,int>> sym_idx; for (int i = 0; i < 8; ++i) for (int j = i; j < 8; ++j) sym_idx.push_back({i, j});
    auto apply_set = [&](int gid, const vector<int>& s) -> vector<int> {
        vector<int> out(s.size()); const auto& pr = perm_ray[gid]; for (size_t i = 0; i < s.size(); ++i) out[i] = pr[s[i]]; sort(out.begin(), out.end()); return out;
    };
    vector<array<array<uint64_t, 8>, 8>> G_mod[2]; vector<uint64_t> G_invh[2];
    for (int mi = 0; mi < 2; ++mi) {
        uint64_t mod = MODS[mi]; G_mod[mi].resize(NG); G_invh[mi].resize(NG);
        for (int gid = 0; gid < NG; ++gid) {
            G_invh[mi][gid] = powmod((uint64_t)G_h[gid], mod - 2, mod);
            for (int i = 0; i < 8; ++i) for (int j = 0; j < 8; ++j) { long long x = G[gid][i][j]; G_mod[mi][gid][i][j] = x >= 0 ? (uint64_t)x : (uint64_t)(x + (long long)mod); }
        }
    }
    auto conj_sym36 = [&](int mi, int gid, const array<uint64_t, 36>& S36) -> array<uint64_t, 36> {
        uint64_t mod = MODS[mi]; const auto& gm = G_mod[mi][gid]; uint64_t ih = G_invh[mi][gid];
        uint64_t M[8][8], GM[8][8];
        for (int s = 0; s < 36; ++s) { int r = sym_idx[s].first, c = sym_idx[s].second; M[r][c] = M[c][r] = S36[s]; }
        for (int i = 0; i < 8; ++i) for (int k = 0; k < 8; ++k) { uint64_t s = 0; for (int t = 0; t < 8; ++t) if (gm[i][t]) s = addm(s, mulm(gm[i][t], M[t][k], mod), mod); GM[i][k] = s; }
        array<uint64_t, 36> out{};
        for (int s = 0; s < 36; ++s) { int r = sym_idx[s].first, c = sym_idx[s].second; uint64_t v = 0; for (int k = 0; k < 8; ++k) if (gm[c][k]) v = addm(v, mulm(GM[r][k], gm[c][k], mod), mod); out[s] = mulm(v, ih, mod); }
        return out;
    };
    auto conj_sym36_q = [&](int gid, const array<Frac, 36>& S36) -> array<Frac, 36> {
        i128 lcm = 1; for (int s = 0; s < 36; ++s) lcm = lcm / gcd128(lcm, S36[s].d) * S36[s].d;
        i128 M[8][8], GM[8][8];
        for (int s = 0; s < 36; ++s) { int r = sym_idx[s].first, c = sym_idx[s].second; M[r][c] = M[c][r] = S36[s].n * (lcm / S36[s].d); }
        const auto& g = G[gid]; i128 denom = lcm * (i128)G_h[gid];
        for (int i = 0; i < 8; ++i) for (int k = 0; k < 8; ++k) { i128 s = 0; for (int t = 0; t < 8; ++t) if (g[i][t]) s += (i128)g[i][t]*M[t][k]; GM[i][k] = s; }
        array<Frac, 36> out{};
        for (int s = 0; s < 36; ++s) { int r = sym_idx[s].first, c = sym_idx[s].second; i128 v = 0; for (int k = 0; k < 8; ++k) if (g[c][k]) v += GM[r][k]*(i128)g[c][k]; out[s] = Frac(v, denom); }
        return out;
    };
    auto edge_invariant_basis = [&](const vector<int>& stab_e) -> vector<array<int, 5>> {
        vector<int> comp_id(5, -1), comp_sgn(5, 0); vector<array<int, 5>> basis;
        for (int s = 0; s < 5; ++s) {
            if (comp_id[s] != -1) continue;
            int cid = (int)basis.size(); bool valid = true;
            queue<int> q; q.push(s); comp_id[s] = cid; comp_sgn[s] = 1; vector<int> members = {s};
            while (!q.empty()) {
                int u = q.front(); q.pop();
                for (int gid : stab_e) {
                    int val = rho[gid][u], v = std::abs(val) - 1, sgn = val > 0 ? 1 : -1;
                    int ts = comp_sgn[u] * sgn;
                    if (comp_id[v] == -1) { comp_id[v] = cid; comp_sgn[v] = ts; members.push_back(v); q.push(v); }
                    else if (comp_sgn[v] != ts) valid = false;
                }
            }
            if (valid) { array<int, 5> b{}; for (int m : members) b[m] = comp_sgn[m]; basis.push_back(b); }
        }
        return basis;
    };

    struct SolveRes { int vars, eqs, rank, nullity; bool consistent; vector<uint64_t> masses; };
    auto solve_family = [&](const vector<int>& idx2, const vector<int>& idx3, const vector<int>& idx4, int n_primes, bool do_raw_dump) {
        array<vector<SubspaceData>, 5> levels;
        for (int k = 0; k < 5; ++k) { SubspaceData sd; sd.rays = {ray_reps[k]}; sd.size = ray_sizes[k]; sd.dim = 1; sd.dual_id = -1; levels[1].push_back(std::move(sd)); }
        for (int i : idx2) { SubspaceData sd; sd.rays = reps2[i]; sd.size = sizes2[i]; sd.dim = 2; sd.dual_id = -1; levels[2].push_back(std::move(sd)); }
        for (int i : idx3) { SubspaceData sd; sd.rays = reps3[i]; sd.size = sizes3[i]; sd.dim = 3; sd.dual_id = -1; levels[3].push_back(std::move(sd)); }
        unordered_map<int, int> map4;
        for (size_t ni = 0; ni < idx4.size(); ++ni) map4[idx4[ni]] = (int)ni;
        for (int i : idx4) { SubspaceData sd; sd.rays = reps4[i]; sd.size = sizes4[i]; sd.dim = 4; sd.dual_id = map4.at(dual4[i]); levels[4].push_back(std::move(sd)); }
        int max_lev_pres = idx4.empty() ? 3 : 4;
        array<unordered_map<vector<int>, pair<int,int>, VecIntHash>, 4> orb_map;
        for (int lev = 1; lev <= max_lev_pres; ++lev) {
            for (int oid = 0; oid < (int)levels[lev].size(); ++oid) {
                auto& sd = levels[lev][oid]; auto P = projector_from_rays(sd.rays, A);
                array<array<Frac, 8>, 8> Q{}; for (int i = 0; i < 8; ++i) for (int j = 0; j < 8; ++j) Q[i][j] = Frac(i == j ? 1 : 0) - P[i][j];
                for (int s = 0; s < 36; ++s) sd.P_q[s] = P[sym_idx[s].first][sym_idx[s].second];
                for (int c = 0; c < 5; ++c) {
                    array<array<Frac, 8>, 8> PC{}, QC{};
                    for (int i = 0; i < 8; ++i) for (int k = 0; k < 8; ++k) {
                        Frac sp(0), sq(0);
                        for (int t = 0; t < 8; ++t) { if (C5[c][t][k]==1) { sp=sp+P[i][t]; sq=sq+Q[i][t]; } else if (C5[c][t][k]==-1) { sp=sp-P[i][t]; sq=sq-Q[i][t]; } }
                        PC[i][k] = sp; QC[i][k] = sq;
                    }
                    for (int s = 0; s < 36; ++s) {
                        int r = sym_idx[s].first, col = sym_idx[s].second; Frac vp(0), vq(0);
                        for (int k = 0; k < 8; ++k) { vp = vp + PC[r][k]*P[k][col]; vq = vq + QC[r][k]*Q[k][col]; }
                        sd.PCP_q[c*36+s] = vp; sd.QCQ_q[c*36+s] = vq;
                    }
                }
                for (int mi = 0; mi < n_primes; ++mi) {
                    uint64_t mod = MODS[mi];
                    for (int s = 0; s < 36; ++s) sd.P_mod[mi][s] = frac_mod(sd.P_q[s], mod);
                    for (int r = 0; r < 180; ++r) { sd.PCP_mod[mi][r] = frac_mod(sd.PCP_q[r], mod); sd.QCQ_mod[mi][r] = frac_mod(sd.QCQ_q[r], mod); }
                }
                for (int gid = 0; gid < NG; ++gid) {
                    if (lev <= 3) {
                        auto img = apply_set(gid, sd.rays);
                        if (img == sd.rays) sd.stab.push_back(gid);
                        auto it = orb_map[lev].find(img); if (it == orb_map[lev].end()) orb_map[lev].emplace(std::move(img), make_pair(oid, gid));
                    } else {
                        bool ok = true; const auto& pr = perm_ray[gid];
                        for (int r : sd.rays) if (!binary_search(sd.rays.begin(), sd.rays.end(), (int)pr[r])) { ok = false; break; }
                        if (ok) sd.stab.push_back(gid);
                    }
                }
                assert(NG / (int)sd.stab.size() == sd.size);
            }
        }
        auto find_incoming = [&](int lev_hi, const vector<int>& S_W) -> vector<vector<int>> {
            vector<vector<int>> res;
            if (lev_hi == 2) { for (int r : S_W) { vector<int> v = {r}; if (orb_map[1].find(v) != orb_map[1].end()) res.push_back(v); } sort(res.begin(), res.end()); return res; }
            vector<Vec8> raw; for (int r : S_W) raw.push_back(A[r]);
            vector<Vec8> Bi = int_orth_basis(raw);
            int nw = (int)S_W.size();
            if (lev_hi == 3) {
                vector<array<i128, 3>> coords(nw);
                for (int i = 0; i < nw; ++i) for (int c = 0; c < 3; ++c) coords[i][c] = dot8(Bi[c], A[S_W[i]]);
                map<array<i128, 3>, vector<int>> buckets;
                for (int i = 0; i < nw; ++i) for (int j = i+1; j < nw; ++j) {
                    array<i128, 3> n3 = {coords[i][1]*coords[j][2]-coords[i][2]*coords[j][1], coords[i][2]*coords[j][0]-coords[i][0]*coords[j][2], coords[i][0]*coords[j][1]-coords[i][1]*coords[j][0]};
                    if (!primitive_i128(n3)) continue;
                    auto& b = buckets[n3]; b.push_back(S_W[i]); b.push_back(S_W[j]);
                }
                for (auto& kv : buckets) { auto& v = kv.second; sort(v.begin(), v.end()); v.erase(unique(v.begin(), v.end()), v.end()); if (orb_map[2].find(v) != orb_map[2].end()) res.push_back(std::move(v)); }
                sort(res.begin(), res.end()); return res;
            }
            vector<array<i128, 4>> coords(nw);
            for (int i = 0; i < nw; ++i) for (int c = 0; c < 4; ++c) coords[i][c] = dot8(Bi[c], A[S_W[i]]);
            map<array<i128, 6>, vector<int>> pl_buckets; vector<tuple<int,int,array<i128, 6>>> pl_reps;
            for (int i = 0; i < nw; ++i) for (int j = i+1; j < nw; ++j) {
                array<i128, 6> pl = {
                    coords[i][0]*coords[j][1]-coords[i][1]*coords[j][0], coords[i][0]*coords[j][2]-coords[i][2]*coords[j][0],
                    coords[i][0]*coords[j][3]-coords[i][3]*coords[j][0], coords[i][1]*coords[j][2]-coords[i][2]*coords[j][1],
                    coords[i][1]*coords[j][3]-coords[i][3]*coords[j][1], coords[i][2]*coords[j][3]-coords[i][3]*coords[j][2]
                };
                if (!primitive_i128(pl)) continue;
                auto& b = pl_buckets[pl]; if (b.empty()) pl_reps.push_back({i, j, pl}); b.push_back(S_W[i]); b.push_back(S_W[j]);
            }
            vector<pair<int,int>> vpls;
            for (auto& t : pl_reps) { auto& v = pl_buckets[get<2>(t)]; sort(v.begin(), v.end()); v.erase(unique(v.begin(), v.end()), v.end()); if (orb_map[2].find(v) != orb_map[2].end()) vpls.push_back({get<0>(t), get<1>(t)}); }
            set<array<i128, 4>> seen_n4;
            for (auto [i, j] : vpls) for (int k = 0; k < nw; ++k) {
                if (k == i || k == j) continue;
                array<i128, 4> n4;
                for (int r = 0; r < 4; ++r) { i128 m[3][3]; int col = 0; for (int c = 0; c < 4; ++c) if (c != r) { m[0][col]=coords[i][c]; m[1][col]=coords[j][c]; m[2][col]=coords[k][c]; ++col; } n4[r] = ((r&1)?-1:1)*det3(m); }
                if (!primitive_i128(n4) || !seen_n4.insert(n4).second) continue;
                vector<int> sv; for (int x = 0; x < nw; ++x) if (n4[0]*coords[x][0]+n4[1]*coords[x][1]+n4[2]*coords[x][2]+n4[3]*coords[x][3]==0) sv.push_back(S_W[x]);
                if (orb_map[3].find(sv) != orb_map[3].end()) res.push_back(std::move(sv));
            }
            return res;
        };

        int off_p[5] = {0, 0, 5, 5 + (int)levels[2].size(), 5 + (int)levels[2].size() + (int)levels[3].size()};
        int NP = off_p[4] + (int)levels[4].size();
        vector<vector<uint64_t>> block_p_rows[4][2];

        // Optional exact rational matrix dump on active rows of certificate!
        map<array<int, 3>, vector<int>> active_rows;
        ofstream fraw;
        if (do_raw_dump && !cert_path.empty() && !raw_dump_path.empty()) {
            ifstream fc(cert_path);
            int nc; fc >> nc;
            for (int i = 0; i < nc; ++i) {
                int lv, is_in, oid, r_raw; string sn, sd; fc >> lv >> is_in >> oid >> r_raw >> sn >> sd;
                active_rows[{lv, is_in, oid}].push_back(r_raw);
            }
            fraw.open(raw_dump_path);
            int NP3 = off_p[4];
            fraw << NP3; for (int k = 0; k < 5; ++k) fraw << " " << levels[1][k].size; fraw << "\n";
            for (const auto& [key, rlist] : active_rows) {
                int lv = key[0], is_in = key[1], oid = key[2];
                int p_col = is_in ? (off_p[lv+1] + oid) : (off_p[lv] + oid);
                const auto& arr = is_in ? levels[lv+1][oid].PCP_q : levels[lv][oid].QCQ_q;
                for (int r_raw : rlist) {
                    Frac v = Frac(0) - arr[r_raw];
                    if (v.n != 0) fraw << "P " << lv << " " << is_in << " " << oid << " " << r_raw << " " << p_col << " " << to_str128(v.n) << " " << to_str128(v.d) << "\n";
                }
            }
        }

        for (int lev = 1; lev < max_lev_pres; ++lev) {
            int n_lo = (int)levels[lev].size(), n_hi = (int)levels[lev+1].size();
            struct EO { int o_lo, o_hi, tau_start; vector<array<int, 5>> basis; vector<array<uint64_t, 180>> in_c[2], out_c[2]; };
            vector<EO> eorbs; vector<vector<int>> by_hi(n_hi), by_lo(n_lo); int total_tau = 0;
            for (int o_hi = 0; o_hi < n_hi; ++o_hi) {
                const auto& W_sd = levels[lev+1][o_hi]; auto inc = find_incoming(lev+1, W_sd.rays);
                unordered_set<vector<int>, VecIntHash> visited;
                for (const auto& U1 : inc) {
                    if (visited.find(U1) != visited.end()) continue;
                    unordered_map<vector<int>, int, VecIntHash> u_orb_gid; vector<int> stab_e;
                    for (int gid : W_sd.stab) { auto img = apply_set(gid, U1); if (img == U1) stab_e.push_back(gid); if (u_orb_gid.find(img) == u_orb_gid.end()) u_orb_gid.emplace(std::move(img), gid); }
                    for (const auto& kv : u_orb_gid) visited.insert(kv.first);
                    auto [o_lo, g_rep_to_U1] = orb_map[lev].at(U1); int h_U1_to_rep = G_inv[g_rep_to_U1];
                    const auto& U_sd = levels[lev][o_lo];
                    auto basis = edge_invariant_basis(stab_e); if (basis.empty()) continue;
                    EO eo; eo.o_lo = o_lo; eo.o_hi = o_hi; eo.basis = basis; eo.tau_start = total_tau;
                    int d = (int)basis.size(); int t0_idx = total_tau; total_tau += d;
                    for (int mi = 0; mi < n_primes; ++mi) {
                        uint64_t mod = MODS[mi]; eo.in_c[mi].assign(d, array<uint64_t, 180>{}); eo.out_c[mi].assign(d, array<uint64_t, 180>{});
                        auto P_U1 = conj_sym36(mi, g_rep_to_U1, U_sd.P_mod[mi]);
                        for (const auto& kv : u_orb_gid) {
                            int gid = kv.second; auto P_Uimg = conj_sym36(mi, gid, P_U1);
                            array<uint64_t, 36> Re{}; for (int s = 0; s < 36; ++s) Re[s] = subm(W_sd.P_mod[mi][s], P_Uimg[s], mod);
                            for (int m = 0; m < d; ++m) { auto rb = apply_rho(rho[gid], basis[m]); for (int j = 0; j < 5; ++j) if (rb[j]) { uint64_t cf = rb[j]>0?(uint64_t)rb[j]:(uint64_t)(mod+rb[j]); for (int s = 0; s < 36; ++s) eo.in_c[mi][m][j*36+s] = addm(eo.in_c[mi][m][j*36+s], mulm(cf, Re[s], mod), mod); } }
                        }
                        uint64_t inv_se = powmod((uint64_t)stab_e.size(), mod - 2, mod);
                        auto P_W1 = conj_sym36(mi, h_U1_to_rep, W_sd.P_mod[mi]);
                        vector<array<int, 5>> bp(d); for (int m = 0; m < d; ++m) bp[m] = apply_rho(rho[h_U1_to_rep], basis[m]);
                        for (int gid : U_sd.stab) {
                            auto P_Wimg = conj_sym36(mi, gid, P_W1);
                            array<uint64_t, 36> Re{}; for (int s = 0; s < 36; ++s) Re[s] = subm(P_Wimg[s], U_sd.P_mod[mi][s], mod);
                            for (int m = 0; m < d; ++m) { auto rb = apply_rho(rho[gid], bp[m]); for (int j = 0; j < 5; ++j) if (rb[j]) { uint64_t cf = rb[j]>0?(uint64_t)rb[j]:(uint64_t)(mod+rb[j]); for (int s = 0; s < 36; ++s) eo.out_c[mi][m][j*36+s] = addm(eo.out_c[mi][m][j*36+s], mulm(cf, Re[s], mod), mod); } }
                        }
                        for (int m = 0; m < d; ++m) for (int r = 0; r < 180; ++r) eo.out_c[mi][m][r] = mulm(eo.out_c[mi][m][r], inv_se, mod);
                    }
                    if (fraw.is_open() && lev <= 2) {
                        auto it_in = active_rows.find({lev, 1, o_hi});
                        if (it_in != active_rows.end()) {
                            vector<array<Frac, 180>> iq(d); auto P_U1 = conj_sym36_q(g_rep_to_U1, U_sd.P_q);
                            for (const auto& kv : u_orb_gid) {
                                int gid = kv.second; auto P_Uimg = conj_sym36_q(gid, P_U1);
                                array<Frac, 36> Re{}; for (int s = 0; s < 36; ++s) Re[s] = W_sd.P_q[s] - P_Uimg[s];
                                for (int m = 0; m < d; ++m) { auto rb = apply_rho(rho[gid], basis[m]); for (int j = 0; j < 5; ++j) if (rb[j]) { Frac cf(rb[j]); for (int s = 0; s < 36; ++s) if (Re[s].n) iq[m][j*36+s] = iq[m][j*36+s] + cf*Re[s]; } }
                            }
                            for (int r_raw : it_in->second) for (int m = 0; m < d; ++m) if (iq[m][r_raw].n)
                                fraw << "T " << lev << " 1 " << o_hi << " " << r_raw << " " << (t0_idx+m) << " " << to_str128(iq[m][r_raw].n) << " " << to_str128(iq[m][r_raw].d) << "\n";
                        }
                        auto it_out = active_rows.find({lev, 0, o_lo});
                        if (it_out != active_rows.end()) {
                            vector<array<Frac, 180>> oq(d); auto P_W1 = conj_sym36_q(h_U1_to_rep, W_sd.P_q);
                            vector<array<int, 5>> bp(d); for (int m = 0; m < d; ++m) bp[m] = apply_rho(rho[h_U1_to_rep], basis[m]);
                            for (int gid : U_sd.stab) {
                                auto P_Wimg = conj_sym36_q(gid, P_W1);
                                array<Frac, 36> Re{}; for (int s = 0; s < 36; ++s) Re[s] = P_Wimg[s] - U_sd.P_q[s];
                                for (int m = 0; m < d; ++m) { auto rb = apply_rho(rho[gid], bp[m]); for (int j = 0; j < 5; ++j) if (rb[j]) { Frac cf(rb[j]); for (int s = 0; s < 36; ++s) if (Re[s].n) oq[m][j*36+s] = oq[m][j*36+s] + cf*Re[s]; } }
                            }
                            Frac inv_se(1, (i128)stab_e.size());
                            for (int r_raw : it_out->second) for (int m = 0; m < d; ++m) { Frac v = oq[m][r_raw]*inv_se; if (v.n) fraw << "T " << lev << " 0 " << o_lo << " " << r_raw << " " << (t0_idx+m) << " " << to_str128(v.n) << " " << to_str128(v.d) << "\n"; }
                        }
                    }
                    int ei = (int)eorbs.size(); by_hi[o_hi].push_back(ei); by_lo[o_lo].push_back(ei); eorbs.push_back(std::move(eo));
                }
            }
            for (int mi = 0; mi < n_primes; ++mi) {
                uint64_t mod = MODS[mi];
                vector<pair<int, uint64_t>> tau_p(total_tau, {-1, 0}); vector<vector<pair<int, uint64_t>>> tau_z(total_tau); int total_z = 0;
                for (int o_hi = 0; o_hi < n_hi; ++o_hi) {
                    vector<int> tcols; for (int ei : by_hi[o_hi]) for (int m = 0; m < (int)eorbs[ei].basis.size(); ++m) tcols.push_back(eorbs[ei].tau_start + m);
                    int nt = (int)tcols.size(); vector<vector<uint64_t>> M(180, vector<uint64_t>(nt + 1, 0)); int cp = 0;
                    for (int ei : by_hi[o_hi]) for (int m = 0; m < (int)eorbs[ei].basis.size(); ++m) { for (int r = 0; r < 180; ++r) M[r][cp] = eorbs[ei].in_c[mi][m][r]; ++cp; }
                    for (int r = 0; r < 180; ++r) M[r][nt] = levels[lev+1][o_hi].PCP_mod[mi][r];
                    int r = 0; vector<int> piv_c; vector<char> is_piv(nt, 0);
                    for (int c = 0; c < nt && r < 180; ++c) {
                        int piv = -1; for (int i = r; i < 180; ++i) if (M[i][c]) { piv = i; break; } if (piv == -1) continue;
                        swap(M[r], M[piv]); uint64_t iv = powmod(M[r][c], mod - 2, mod);
                        for (int j = c; j <= nt; ++j) M[r][j] = mulm(M[r][j], iv, mod);
                        for (int i = 0; i < 180; ++i) if (i != r && M[i][c]) { uint64_t f = M[i][c]; for (int j = c; j <= nt; ++j) M[i][j] = subm(M[i][j], mulm(f, M[r][j], mod), mod); }
                        piv_c.push_back(c); is_piv[c] = 1; ++r;
                    }
                    bool p_zero = false; for (int i = r; i < 180; ++i) if (M[i][nt]) { p_zero = true; break; }
                    int p_col = off_p[lev+1] + o_hi;
                    if (p_zero) { vector<uint64_t> zrow(NP + 1, 0); zrow[p_col] = 1; block_p_rows[lev][mi].push_back(std::move(zrow)); }
                    vector<int> free_c, free_z;
                    for (int c = 0; c < nt; ++c) if (!is_piv[c]) { int zid = total_z++; free_c.push_back(c); free_z.push_back(zid); tau_z[tcols[c]].push_back({zid, 1}); }
                    for (int row = 0; row < r; ++row) {
                        int tc = tcols[piv_c[row]]; if (!p_zero && M[row][nt]) tau_p[tc] = {p_col, M[row][nt]};
                        for (size_t fi = 0; fi < free_c.size(); ++fi) if (M[row][free_c[fi]]) tau_z[tc].push_back({free_z[fi], mod - M[row][free_c[fi]]});
                    }
                }
                vector<pair<vector<pair<int,uint64_t>>, vector<pair<int,uint64_t>>>> out_eqs;
                for (int o_lo = 0; o_lo < n_lo; ++o_lo) {
                    vector<int> tcols; for (int ei : by_lo[o_lo]) for (int m = 0; m < (int)eorbs[ei].basis.size(); ++m) tcols.push_back(eorbs[ei].tau_start + m);
                    int nt = (int)tcols.size(); vector<vector<uint64_t>> M(180, vector<uint64_t>(nt + 1, 0)); int cp = 0;
                    for (int ei : by_lo[o_lo]) for (int m = 0; m < (int)eorbs[ei].basis.size(); ++m) { for (int r = 0; r < 180; ++r) M[r][cp] = eorbs[ei].out_c[mi][m][r]; ++cp; }
                    for (int r = 0; r < 180; ++r) M[r][nt] = levels[lev][o_lo].QCQ_mod[mi][r] ? (mod - levels[lev][o_lo].QCQ_mod[mi][r]) : 0;
                    int r = 0;
                    for (int c = 0; c <= nt && r < 180; ++c) {
                        int piv = -1; for (int i = r; i < 180; ++i) if (M[i][c]) { piv = i; break; } if (piv == -1) continue;
                        swap(M[r], M[piv]); uint64_t iv = powmod(M[r][c], mod - 2, mod);
                        for (int j = c; j <= nt; ++j) M[r][j] = mulm(M[r][j], iv, mod);
                        for (int i = 0; i < 180; ++i) if (i != r && M[i][c]) { uint64_t f = M[i][c]; for (int j = c; j <= nt; ++j) M[i][j] = subm(M[i][j], mulm(f, M[r][j], mod), mod); }
                        ++r;
                    }
                    int p_lo_col = off_p[lev] + o_lo;
                    for (int i = 0; i < r; ++i) {
                        unordered_map<int, uint64_t> zacc, pacc; if (M[i][nt]) pacc[p_lo_col] = M[i][nt];
                        for (int j = 0; j < nt; ++j) if (M[i][j]) {
                            uint64_t a = M[i][j]; int tc = tcols[j]; auto [ph_col, ph_val] = tau_p[tc];
                            if (ph_col >= 0 && ph_val) pacc[ph_col] = addm(pacc[ph_col], mulm(a, ph_val, mod), mod);
                            for (auto [zid, zv] : tau_z[tc]) zacc[zid] = addm(zacc[zid], mulm(a, zv, mod), mod);
                        }
                        vector<pair<int,uint64_t>> zs, ps; for (auto [k, v] : zacc) if (v) zs.push_back({k, v}); for (auto [k, v] : pacc) if (v) ps.push_back({k, v});
                        sort(zs.begin(), zs.end()); sort(ps.begin(), ps.end());
                        if (!zs.empty() || !ps.empty()) out_eqs.push_back({std::move(zs), std::move(ps)});
                    }
                }
                int p_base = off_p[lev], p_span = n_lo + n_hi, ncols = total_z + p_span;
                vector<int> piv_of_col(total_z, -1); vector<vector<pair<int,uint64_t>>> piv_rows;
                sort(out_eqs.begin(), out_eqs.end(), [](const auto& a, const auto& b) { return a.first.size() < b.first.size(); });
                vector<uint64_t> dense(ncols, 0); vector<int> touched;
                for (const auto& eq : out_eqs) {
                    touched.clear();
                    for (auto [c, v] : eq.first) { dense[c] = v; touched.push_back(c); }
                    for (auto [c, v] : eq.second) { int cc = total_z + (c - p_base); dense[cc] = v; touched.push_back(cc); }
                    priority_queue<int, vector<int>, greater<int>> pq; for (auto [c, v] : eq.first) pq.push(c);
                    int chosen_piv = -1;
                    while (!pq.empty()) {
                        int c = pq.top(); pq.pop(); if (dense[c] == 0) continue;
                        int pid = piv_of_col[c]; if (pid == -1) { chosen_piv = c; break; }
                        uint64_t f = dense[c]; dense[c] = 0;
                        for (auto [k, v] : piv_rows[pid]) if (k != c) {
                            uint64_t sub = mulm(f, v, mod);
                            if (dense[k] == 0) { touched.push_back(k); if (k < total_z) pq.push(k); }
                            dense[k] = subm(dense[k], sub, mod);
                        }
                    }
                    if (chosen_piv != -1) {
                        uint64_t iv = powmod(dense[chosen_piv], mod - 2, mod); vector<pair<int,uint64_t>> prow;
                        for (int k : touched) if (dense[k]) { prow.push_back({k, mulm(dense[k], iv, mod)}); dense[k] = 0; }
                        sort(prow.begin(), prow.end()); piv_of_col[chosen_piv] = (int)piv_rows.size(); piv_rows.push_back(std::move(prow));
                    } else {
                        vector<uint64_t> full_p(NP + 1, 0); bool any_p = false;
                        for (int k : touched) if (dense[k]) { full_p[p_base + (k - total_z)] = dense[k]; dense[k] = 0; any_p = true; }
                        if (any_p) block_p_rows[lev][mi].push_back(std::move(full_p));
                    }
                }
            }
        }
        if (fraw.is_open()) fraw.close();

        auto test_sub = [&](int max_lv, bool add_sd, int mi) -> SolveRes {
            uint64_t mod = MODS[mi]; vector<vector<uint64_t>> M;
            for (int lv = 1; lv <= max_lv; ++lv) for (const auto& r : block_p_rows[lv][mi]) M.push_back(r);
            vector<uint64_t> norm_row(NP + 1, 0); for (int k = 0; k < 5; ++k) norm_row[k] = (uint64_t)levels[1][k].size; norm_row[NP] = 40; M.push_back(std::move(norm_row));
            if (add_sd) {
                for (int k = 0; k < (int)levels[4].size(); ++k) { int d = levels[4][k].dual_id; if (k < d) { vector<uint64_t> srow(NP + 1, 0); srow[off_p[4]+k]=1; srow[off_p[4]+d]=mod-1; M.push_back(std::move(srow)); } }
            }
            int nrows = (int)M.size(), r = 0; vector<int> piv_cols;
            for (int c = 0; c < NP && r < nrows; ++c) {
                int piv = -1; for (int i = r; i < nrows; ++i) if (M[i][c]) { piv = i; break; } if (piv == -1) continue;
                swap(M[r], M[piv]); uint64_t iv = powmod(M[r][c], mod - 2, mod);
                for (int j = c; j <= NP; ++j) M[r][j] = mulm(M[r][j], iv, mod);
                for (int i = 0; i < nrows; ++i) if (i != r && M[i][c]) { uint64_t f = M[i][c]; for (int j = c; j <= NP; ++j) M[i][j] = subm(M[i][j], mulm(f, M[r][j], mod), mod); }
                piv_cols.push_back(c); ++r;
            }
            bool incons = false; for (int i = r; i < nrows; ++i) if (M[i][NP]) incons = true;
            int nvars = max_lv == 1 ? off_p[3] : (max_lv == 2 ? off_p[4] : NP);
            vector<uint64_t> ms;
            if (!incons) {
                vector<uint64_t> psol(NP, 0); for (int i = 0; i < r; ++i) psol[piv_cols[i]] = M[i][NP];
                for (int lv = 1; lv <= max_lv + 1; ++lv) {
                    uint64_t s = 0; for (int k = 0; k < (int)levels[lv].size(); ++k) s = addm(s, mulm((uint64_t)levels[lv][k].size, psol[off_p[lv]+k], mod), mod);
                    ms.push_back(s);
                }
            }
            return {nvars, nrows, r, nvars - r, !incons, ms};
        };
        map<string, SolveRes> out;
        for (int mi = 0; mi < n_primes; ++mi) {
            string pfx = mi == 0 ? "m1_" : "m2_";
            out[pfx + "L0..L2"] = test_sub(1, false, mi);
            out[pfx + "L0..L3"] = test_sub(2, false, mi);
            if (max_lev_pres == 4) {
                out[pfx + "L0..L4_nosd"] = test_sub(3, false, mi);
                out[pfx + "L0..L4_sd"] = test_sub(3, true, mi);
            }
        }
        return out;
    };

    // Run 1: Surviving 5 / 71 / 344 / 683 fixed point (BOTH primes + exact raw matrix dump!)
    auto res_surv = solve_family(surv2, surv3, surv4, 2, true);
    assert(res_surv["m1_L0..L2"].consistent && res_surv["m1_L0..L2"].masses == vector<uint64_t>({40, 460}));
    assert(!res_surv["m1_L0..L3"].consistent && !res_surv["m2_L0..L3"].consistent);
    assert(!res_surv["m1_L0..L4_nosd"].consistent && !res_surv["m2_L0..L4_nosd"].consistent);
    assert(!res_surv["m1_L0..L4_sd"].consistent && !res_surv["m2_L0..L4_sd"].consistent);
    cout << "Stage 2 Surviving 5/71/344/683 DONE (" << chrono::duration<double>(chrono::steady_clock::now()-t0).count() << "s): "
         << "L0..L2 CONSISTENT (P1=40,P2=460); L0..L3 & L0..L4(sd) INCONSISTENT mod both primes!" << endl;

    // Run 2: Positive control on ALL 170 L2 + ALL 2,329 L3 unpruned!
    vector<int> all2(170), all3(N3), empty4;
    iota(all2.begin(), all2.end(), 0); iota(all3.begin(), all3.end(), 0);
    auto res_all = solve_family(all2, all3, empty4, 1, false);
    assert(res_all["m1_L0..L3"].consistent && res_all["m1_L0..L3"].masses == vector<uint64_t>({40, 460, 2008}));
    cout << "Stage 3 Unpruned 5/170/2329 Positive Control DONE (" << chrono::duration<double>(chrono::steady_clock::now()-t0).count()
         << "s): L0..L3 CONSISTENT (rk=" << res_all["m1_L0..L3"].rank << "/" << res_all["m1_L0..L3"].vars << ", P1=40, P2=460, P3=2008)!" << endl;

    if (!json_out_path.empty()) {
        int n_sd_fixed = 0, n_sd_pairs = 0;
        for (int i : surv4) { if (dual4[i] == i) ++n_sd_fixed; else if (i < dual4[i]) ++n_sd_pairs; }
        ofstream jf(json_out_path);
        jf << "{\n";
        jf << "  \"symmetry_group_order\": " << NG << ",\n";
        jf << "  \"ray_count\": " << NR << ",\n";
        jf << "  \"ray_orbit_sizes\": ["; for (size_t i = 0; i < ray_sizes.size(); ++i) jf << (i?", ":"") << ray_sizes[i]; jf << "],\n";
        jf << "  \"census_orbits\": {\"L1\": 5, \"L2\": 170, \"L3\": " << N3 << ", \"L4_sd\": " << N4 << "},\n";
        jf << "  \"prune_trajectory\": [";
        for (size_t i = 0; i < prune_hist.size(); ++i) jf << (i?", ":"") << "[" << prune_hist[i][0] << "," << prune_hist[i][1] << "," << prune_hist[i][2] << "]";
        jf << "],\n";
        jf << "  \"surviving_fixed_point\": {\"L1\": 5, \"L2\": 71, \"L2_planes\": " << surv2_planes << ", \"L3\": 344, \"L4_sd\": 683, \"L4_self_dual_fixed\": " << n_sd_fixed << ", \"L4_dual_pairs\": " << n_sd_pairs << "},\n";
        auto dump_sr = [&](const string& name, const SolveRes& sr, bool comma) {
            jf << "  \"" << name << "\": {\"vars\": " << sr.vars << ", \"eqs\": " << sr.eqs << ", \"rank\": " << sr.rank
               << ", \"nullity\": " << sr.nullity << ", \"consistent\": " << (sr.consistent?"true":"false") << ", \"implied_masses\": [";
            for (size_t i = 0; i < sr.masses.size(); ++i) jf << (i?", ":"") << sr.masses[i];
            jf << "]}" << (comma ? "," : "") << "\n";
        };
        dump_sr("surv_L0_L2_mod1", res_surv["m1_L0..L2"], true);
        dump_sr("surv_L0_L3_mod1", res_surv["m1_L0..L3"], true);
        dump_sr("surv_L0_L3_mod2", res_surv["m2_L0..L3"], true);
        dump_sr("surv_L0_L4_nosd_mod1", res_surv["m1_L0..L4_nosd"], true);
        dump_sr("surv_L0_L4_sd_mod1", res_surv["m1_L0..L4_sd"], true);
        dump_sr("surv_L0_L4_sd_mod2", res_surv["m2_L0..L4_sd"], true);
        dump_sr("unpruned_pos_ctrl_L0_L3_mod1", res_all["m1_L0..L3"], false);
        jf << "}\n";
        jf.close();
    }
    return 0;
}

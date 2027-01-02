// hlab.cpp: F_p Jacobian ring laboratory for sextic fourfolds (w2_t3 thread).
// Lines 17..817 and 1188..1242 are copied verbatim from blind_mf_eval_kernel.cpp (track4 kernel),
// then a generalized 16-bit Macaulay tower (p < 65536), Hessian kernels and matrix dumps are added.
#include <set>
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <queue>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

using Mon6 = std::array<uint8_t, 6>;

static int64_t mod_pos(int64_t a, int64_t p) {
    int64_t r = a % p;
    return r < 0 ? r + p : r;
}

static int64_t mod_pow(int64_t base, int64_t exp, int64_t p) {
    int64_t res = 1 % p;
    base = mod_pos(base, p);
    while (exp > 0) {
        if (exp & 1) res = (res * base) % p;
        base = (base * base) % p;
        exp >>= 1;
    }
    return res;
}

static int64_t mod_inv(int64_t a, int64_t p) {
    a = mod_pos(a, p);
    if (a == 0) throw std::runtime_error("Division by zero mod p");
    return mod_pow(a, p - 2, p);
}

// Combinatorial monomial indexing for homogeneous degree d in 6 variables.
struct DegreeBasis {
    int d = 0;
    std::vector<Mon6> mons;
    // Packed 30-bit key (5 bits per exponent, valid up to d = 31) -> index.
    std::unordered_map<uint32_t, int> key_to_idx;

    static uint32_t pack(const Mon6& m) {
        return (uint32_t(m[0]) << 25) | (uint32_t(m[1]) << 20) | (uint32_t(m[2]) << 15) |
               (uint32_t(m[3]) << 10) | (uint32_t(m[4]) << 5) | uint32_t(m[5]);
    }

    void build(int deg) {
        d = deg;
        mons.clear();
        key_to_idx.clear();
        Mon6 cur{};
        auto rec = [&](auto& self, int var, int rem) -> void {
            if (var == 5) {
                cur[5] = static_cast<uint8_t>(rem);
                int idx = static_cast<int>(mons.size());
                mons.push_back(cur);
                key_to_idx[pack(cur)] = idx;
                return;
            }
            for (int e = rem; e >= 0; --e) {
                cur[var] = static_cast<uint8_t>(e);
                self(self, var + 1, rem - e);
            }
        };
        rec(rec, 0, deg);
    }

    int index_of(const Mon6& m) const {
        auto it = key_to_idx.find(pack(m));
        if (it == key_to_idx.end()) throw std::runtime_error("Monomial not found in degree basis");
        return it->second;
    }
};

struct MonTableCache {
    std::vector<DegreeBasis> bases;
    // mul_table[d1][d2][i1 * n2 + i2] -> index in bases[d1 + d2]
    std::map<std::pair<int, int>, std::vector<int>> mul_cache;

    explicit MonTableCache(int max_d) : bases(max_d + 1) {
        for (int d = 0; d <= max_d; ++d) bases[d].build(d);
    }

    const std::vector<int>& get_mul(int d1, int d2) {
        auto key = std::make_pair(d1, d2);
        auto it = mul_cache.find(key);
        if (it != mul_cache.end()) return it->second;
        const auto& b1 = bases[d1];
        const auto& b2 = bases[d2];
        const auto& b3 = bases[d1 + d2];
        std::vector<int> tbl(b1.mons.size() * b2.mons.size());
        for (size_t i = 0; i < b1.mons.size(); ++i) {
            for (size_t j = 0; j < b2.mons.size(); ++j) {
                Mon6 prod{};
                for (int v = 0; v < 6; ++v) prod[v] = b1.mons[i][v] + b2.mons[j][v];
                tbl[i * b2.mons.size() + j] = b3.index_of(prod);
            }
        }
        auto res = mul_cache.emplace(key, std::move(tbl));
        return res.first->second;
    }
};

// Sparse homogeneous polynomial: pairs of (monomial_index_in_deg, coeff in 1..p-1).
struct HomPoly {
    int deg = -1;  // -1 means zero polynomial
    std::vector<std::pair<int, int64_t>> terms;
};

static HomPoly make_hom_poly(
    const std::vector<std::array<int64_t, 7>>& raw_terms,
    int64_t p,
    const MonTableCache& cache,
    const std::string& label
) {
    std::map<int, int64_t> acc;
    int inferred_deg = -1;
    for (const auto& t : raw_terms) {
        int d = 0;
        Mon6 m{};
        for (int v = 0; v < 6; ++v) {
            if (t[v] < 0 || t[v] > 25) throw std::runtime_error(label + ": invalid exponent");
            m[v] = static_cast<uint8_t>(t[v]);
            d += static_cast<int>(t[v]);
        }
        int64_t c = mod_pos(t[6], p);
        if (c == 0) continue;
        if (inferred_deg == -1) {
            inferred_deg = d;
        } else if (inferred_deg != d) {
            throw std::runtime_error(label + ": inhomogeneous polynomial entry");
        }
        if (d > static_cast<int>(cache.bases.size()) - 1) {
            throw std::runtime_error(label + ": polynomial degree exceeds cache limit");
        }
        int idx = cache.bases[d].index_of(m);
        acc[idx] = (acc[idx] + c) % p;
    }
    HomPoly out;
    for (const auto& kv : acc) {
        if (kv.second != 0) out.terms.push_back(kv);
    }
    if (!out.terms.empty()) {
        out.deg = inferred_deg;
    }
    return out;
}

// Minimal fast JSON parser supporting objects, arrays, strings, integers, booleans, null.
struct JsonVal {
    enum Type { NUL, BOOL, INT, STR, ARR, OBJ } type = NUL;
    bool b = false;
    int64_t i = 0;
    std::string s;
    std::vector<JsonVal> arr;
    std::map<std::string, JsonVal> obj;

    const JsonVal& at(const std::string& k) const {
        auto it = obj.find(k);
        if (it == obj.end()) throw std::runtime_error("Missing JSON key: " + k);
        return it->second;
    }
    bool has(const std::string& k) const { return obj.find(k) != obj.end(); }
};

class JsonParser {
    const std::string& src;
    size_t pos = 0;

    void skip_ws() {
        while (pos < src.size() && (src[pos] == ' ' || src[pos] == '\t' || src[pos] == '\n' || src[pos] == '\r')) {
            ++pos;
        }
    }

    char peek() {
        skip_ws();
        if (pos >= src.size()) throw std::runtime_error("Unexpected EOF in JSON");
        return src[pos];
    }

    std::string parse_str() {
        skip_ws();
        if (src[pos] != '"') throw std::runtime_error("Expected '\"' in JSON");
        ++pos;
        std::string out;
        while (pos < src.size() && src[pos] != '"') {
            if (src[pos] == '\\') {
                ++pos;
                if (pos >= src.size()) throw std::runtime_error("Invalid escape in JSON");
                char esc = src[pos];
                if (esc == '"' || esc == '\\' || esc == '/') out.push_back(esc);
                else if (esc == 'n') out.push_back('\n');
                else if (esc == 't') out.push_back('\t');
                else if (esc == 'r') out.push_back('\r');
                else out.push_back(esc);
            } else {
                out.push_back(src[pos]);
            }
            ++pos;
        }
        if (pos >= src.size() || src[pos] != '"') throw std::runtime_error("Unterminated string in JSON");
        ++pos;
        return out;
    }

public:
    explicit JsonParser(const std::string& s) : src(s) {}

    JsonVal parse_val() {
        char c = peek();
        if (c == '"') {
            JsonVal v;
            v.type = JsonVal::STR;
            v.s = parse_str();
            return v;
        }
        if (c == '[') {
            ++pos;
            JsonVal v;
            v.type = JsonVal::ARR;
            if (peek() == ']') {
                ++pos;
                return v;
            }
            while (true) {
                v.arr.push_back(parse_val());
                char sep = peek();
                if (sep == ']') {
                    ++pos;
                    break;
                }
                if (sep != ',') throw std::runtime_error("Expected ',' or ']' in JSON array");
                ++pos;
            }
            return v;
        }
        if (c == '{') {
            ++pos;
            JsonVal v;
            v.type = JsonVal::OBJ;
            if (peek() == '}') {
                ++pos;
                return v;
            }
            while (true) {
                std::string key = parse_str();
                if (peek() != ':') throw std::runtime_error("Expected ':' in JSON object");
                ++pos;
                v.obj[key] = parse_val();
                char sep = peek();
                if (sep == '}') {
                    ++pos;
                    break;
                }
                if (sep != ',') throw std::runtime_error("Expected ',' or '}' in JSON object");
                ++pos;
            }
            return v;
        }
        if (c == 't' && src.compare(pos, 4, "true") == 0) {
            pos += 4;
            JsonVal v;
            v.type = JsonVal::BOOL;
            v.b = true;
            return v;
        }
        if (c == 'f' && src.compare(pos, 5, "false") == 0) {
            pos += 5;
            JsonVal v;
            v.type = JsonVal::BOOL;
            v.b = false;
            return v;
        }
        if (c == 'n' && src.compare(pos, 4, "null") == 0) {
            pos += 4;
            JsonVal v;
            v.type = JsonVal::NUL;
            return v;
        }
        // Integer
        skip_ws();
        size_t start = pos;
        if (src[pos] == '-') ++pos;
        if (pos >= src.size() || src[pos] < '0' || src[pos] > '9') {
            throw std::runtime_error(std::string("Unexpected JSON token at char: ") + src[pos]);
        }
        while (pos < src.size() && src[pos] >= '0' && src[pos] <= '9') ++pos;
        JsonVal v;
        v.type = JsonVal::INT;
        v.i = std::stoll(src.substr(start, pos - start));
        return v;
    }
};

static JsonVal load_json_file(const std::string& path) {
    std::ifstream ifs(path);
    if (!ifs) throw std::runtime_error("Cannot open JSON file: " + path);
    std::stringstream ss;
    ss << ifs.rdbuf();
    std::string content = ss.str();
    JsonParser parser(content);
    return parser.parse_val();
}

static std::vector<std::array<int64_t, 7>> parse_raw_poly(const JsonVal& jv) {
    if (jv.type != JsonVal::ARR) throw std::runtime_error("Polynomial must be JSON array of [e0..e5, coeff]");
    std::vector<std::array<int64_t, 7>> out;
    out.reserve(jv.arr.size());
    for (const auto& item : jv.arr) {
        if (item.type != JsonVal::ARR || item.arr.size() != 7) {
            throw std::runtime_error("Monomial tuple must have length 7: [e0,e1,e2,e3,e4,e5,coeff]");
        }
        std::array<int64_t, 7> t{};
        for (int k = 0; k < 7; ++k) {
            if (item.arr[k].type != JsonVal::INT) throw std::runtime_error("Monomial entries must be integers");
            t[k] = item.arr[k].i;
        }
        out.push_back(t);
    }
    return out;
}

// Compute partial derivative dF/dx_v of a homogeneous polynomial F of degree 6 -> degree 5.
static HomPoly partial_deriv(const HomPoly& F, int v, int64_t p, const MonTableCache& cache) {
    if (F.deg < 1) return HomPoly{};
    const auto& b_in = cache.bases[F.deg];
    const auto& b_out = cache.bases[F.deg - 1];
    HomPoly out;
    for (const auto& kv : F.terms) {
        const Mon6& m = b_in.mons[kv.first];
        if (m[v] == 0) continue;
        int64_t c = (kv.second * int64_t(m[v])) % p;
        if (c == 0) continue;
        Mon6 m2 = m;
        m2[v] -= 1;
        out.terms.push_back({b_out.index_of(m2), c});
    }
    std::sort(out.terms.begin(), out.terms.end());
    if (!out.terms.empty()) out.deg = F.deg - 1;
    return out;
}

// Precompute exterior wedge signs for 6 variables (masks 0..63).
struct Exterior6 {
    int pop[64]{};
    int sgn[64][64]{};
    std::vector<int> masks_by_deg[7];
    int mask_pos[64]{};

    Exterior6() {
        for (int m = 0; m < 64; ++m) {
            pop[m] = __builtin_popcount(static_cast<unsigned>(m));
            mask_pos[m] = static_cast<int>(masks_by_deg[pop[m]].size());
            masks_by_deg[pop[m]].push_back(m);
        }
        for (int a = 0; a < 64; ++a) {
            for (int b = 0; b < 64; ++b) {
                if ((a & b) != 0) {
                    sgn[a][b] = 0;
                    continue;
                }
                int inv = 0;
                for (int i = 0; i < 6; ++i) {
                    if ((a >> i) & 1) {
                        for (int j = 0; j < i; ++j) {
                            if ((b >> j) & 1) ++inv;
                        }
                    }
                }
                sgn[a][b] = (inv & 1) ? -1 : 1;
            }
        }
    }
};

// Verify reduced Z-graded matrix factorization block and return P_KL(Q) in S_12 (size 6188).
static std::vector<int64_t> verify_and_compute_block_kl(
    const HomPoly& F,
    int r,
    const std::vector<std::vector<HomPoly>>& A,
    const std::vector<std::vector<HomPoly>>& B,
    int64_t p,
    MonTableCache& cache,
    const Exterior6& ext
) {
    if (r < 4 || r > 64) {
        throw std::runtime_error("Block rank r must satisfy 4 <= r <= 64 (got " + std::to_string(r) + ")");
    }
    if (F.deg != 6) throw std::runtime_error("Target hypersurface F must be homogeneous of degree 6");

    // 1. Reducedness (1 <= deg <= 5) and Z-grading consistency:
    //    deg(A_{ij}) = 6 + a_i - b_j,  deg(B_{ji}) = b_j - a_i.
    //    Graph has 2r vertices: 0..r-1 for a_i, r..2r-1 for b_j.
    //    Potential P[u]: P[i] = a_i, P[r + j] = b_j.
    //    Edge i -> r+j from A_{ij} != 0 enforces P[r+j] - P[i] = 6 - deg(A_{ij}).
    //    Edge r+j -> i from B_{ji} != 0 enforces P[i] - P[r+j] = -deg(B_{ji}), i.e. P[r+j] - P[i] = deg(B_{ji}).
    std::vector<std::vector<std::pair<int, int>>> adj(2 * r);
    for (int i = 0; i < r; ++i) {
        for (int j = 0; j < r; ++j) {
            if (A[i][j].deg != -1) {
                if (A[i][j].deg < 1 || A[i][j].deg > 5) {
                    throw std::runtime_error("Non-reduced entry in A (degree must be in 1..5)");
                }
                int diff = 6 - A[i][j].deg;  // b_j - a_i
                adj[i].push_back({r + j, diff});
                adj[r + j].push_back({i, -diff});
            }
            if (B[j][i].deg != -1) {
                if (B[j][i].deg < 1 || B[j][i].deg > 5) {
                    throw std::runtime_error("Non-reduced entry in B (degree must be in 1..5)");
                }
                int diff = B[j][i].deg;  // b_j - a_i
                adj[i].push_back({r + j, diff});
                adj[r + j].push_back({i, -diff});
            }
        }
    }
    std::vector<int> pot(2 * r, 0);
    std::vector<bool> vis(2 * r, false);
    for (int s = 0; s < 2 * r; ++s) {
        if (vis[s]) continue;
        vis[s] = true;
        pot[s] = 0;
        std::queue<int> q;
        q.push(s);
        while (!q.empty()) {
            int u = q.front();
            q.pop();
            for (const auto& ed : adj[u]) {
                int v = ed.first;
                int w = ed.second;
                if (!vis[v]) {
                    vis[v] = true;
                    pot[v] = pot[u] + w;
                    q.push(v);
                } else if (pot[v] != pot[u] + w) {
                    throw std::runtime_error("Block fails Z-grading consistency in HMF^gr(F)");
                }
            }
        }
    }
    std::vector<int> a_shift(r), b_shift(r);
    for (int i = 0; i < r; ++i) {
        a_shift[i] = pot[i];
        b_shift[i] = pot[r + i];
    }

    // Dense F vector in S_6 for exact comparison.
    const size_t n6 = cache.bases[6].mons.size();
    std::vector<int64_t> F_dense(n6, 0);
    for (const auto& kv : F.terms) F_dense[kv.first] = kv.second;

    // 2. Exact matrix-factorization check: A * B == F * I_r and B * A == F * I_r.
    for (int i = 0; i < r; ++i) {
        for (int k = 0; k < r; ++k) {
            int expected_ab_deg = 6 + a_shift[i] - a_shift[k];
            if (expected_ab_deg < 0 || expected_ab_deg > 10) {
                // Verify all summands are actually zero if outside 0..10.
                for (int j = 0; j < r; ++j) {
                    if (A[i][j].deg != -1 && B[j][k].deg != -1) {
                        throw std::runtime_error("AB degree exceeds bound");
                    }
                }
                if (i == k) throw std::runtime_error("Diagonal AB degree mismatch");
            } else {
                size_t nd = cache.bases[expected_ab_deg].mons.size();
                std::vector<int64_t> acc(nd, 0);
                for (int j = 0; j < r; ++j) {
                    if (A[i][j].deg == -1 || B[j][k].deg == -1) continue;
                    int d1 = A[i][j].deg;
                    int d2 = B[j][k].deg;
                    const auto& mt = cache.get_mul(d1, d2);
                    size_t n2 = cache.bases[d2].mons.size();
                    for (const auto& t1 : A[i][j].terms) {
                        const int base = t1.first * static_cast<int>(n2);
                        for (const auto& t2 : B[j][k].terms) {
                            acc[mt[base + t2.first]] += t1.second * t2.second;
                        }
                    }
                }
                for (size_t idx = 0; idx < nd; ++idx) {
                    int64_t got = acc[idx] % p;
                    int64_t want = (i == k) ? F_dense[idx] : 0;
                    if (got != want) {
                        throw std::runtime_error(
                            "Matrix factorization check A*B == F*I_r FAILED at (" +
                            std::to_string(i) + "," + std::to_string(k) + ")"
                        );
                    }
                }
            }

            int expected_ba_deg = 6 + b_shift[i] - b_shift[k];
            if (expected_ba_deg < 0 || expected_ba_deg > 10) {
                for (int j = 0; j < r; ++j) {
                    if (B[i][j].deg != -1 && A[j][k].deg != -1) {
                        throw std::runtime_error("BA degree exceeds bound");
                    }
                }
                if (i == k) throw std::runtime_error("Diagonal BA degree mismatch");
            } else {
                size_t nd = cache.bases[expected_ba_deg].mons.size();
                std::vector<int64_t> acc(nd, 0);
                for (int j = 0; j < r; ++j) {
                    if (B[i][j].deg == -1 || A[j][k].deg == -1) continue;
                    int d1 = B[i][j].deg;
                    int d2 = A[j][k].deg;
                    const auto& mt = cache.get_mul(d1, d2);
                    size_t n2 = cache.bases[d2].mons.size();
                    for (const auto& t1 : B[i][j].terms) {
                        const int base = t1.first * static_cast<int>(n2);
                        for (const auto& t2 : A[j][k].terms) {
                            acc[mt[base + t2.first]] += t1.second * t2.second;
                        }
                    }
                }
                for (size_t idx = 0; idx < nd; ++idx) {
                    int64_t got = acc[idx] % p;
                    int64_t want = (i == k) ? F_dense[idx] : 0;
                    if (got != want) {
                        throw std::runtime_error(
                            "Matrix factorization check B*A == F*I_r FAILED at (" +
                            std::to_string(i) + "," + std::to_string(k) + ")"
                        );
                    }
                }
            }
        }
    }

    // 3. Compute dA and dB (1-forms: 6 components v = 0..5).
    std::vector<std::vector<std::array<HomPoly, 6>>> dA(r, std::vector<std::array<HomPoly, 6>>(r));
    std::vector<std::vector<std::array<HomPoly, 6>>> dB(r, std::vector<std::array<HomPoly, 6>>(r));
    for (int i = 0; i < r; ++i) {
        for (int j = 0; j < r; ++j) {
            if (A[i][j].deg != -1) {
                for (int v = 0; v < 6; ++v) dA[i][j][v] = partial_deriv(A[i][j], v, p, cache);
            }
            if (B[i][j].deg != -1) {
                for (int v = 0; v < 6; ++v) dB[i][j][v] = partial_deriv(B[i][j], v, p, cache);
            }
        }
    }

    // 4. Compute M = dA ^ dB: r x r matrix of 2-forms (15 masks in ext.masks_by_deg[2]).
    //    M[i][k] has homogeneous polynomial degree 4 + a_i - a_k in [0..8] whenever nonzero!
    //    Wait: can 4 + a_i - a_k exceed 8? Each dA has deg <= 4 and each dB has deg <= 4, so deg <= 8!
    struct Form2Entry {
        int deg = -1;
        std::array<std::vector<std::pair<int, int64_t>>, 15> comp;
    };
    std::vector<std::vector<Form2Entry>> M(r, std::vector<Form2Entry>(r));
    for (int i = 0; i < r; ++i) {
        for (int k = 0; k < r; ++k) {
            int d_ik = 4 + a_shift[i] - a_shift[k];
            if (d_ik < 0 || d_ik > 8) continue;
            size_t nd = cache.bases[d_ik].mons.size();
            std::array<std::vector<int64_t>, 15> dense;
            bool any_active = false;
            for (int j = 0; j < r; ++j) {
                if (A[i][j].deg == -1 || B[j][k].deg == -1) continue;
                int d1 = A[i][j].deg - 1;
                int d2 = B[j][k].deg - 1;
                const auto& mt = cache.get_mul(d1, d2);
                size_t n2 = cache.bases[d2].mons.size();
                for (int u = 0; u < 6; ++u) {
                    if (dA[i][j][u].deg == -1) continue;
                    for (int v = 0; v < 6; ++v) {
                        if (u == v || dB[j][k][v].deg == -1) continue;
                        int m_mask = (1 << u) | (1 << v);
                        int m_pos = ext.mask_pos[m_mask];
                        int sign_uv = (u < v) ? 1 : -1;
                        if (dense[m_pos].empty()) dense[m_pos].assign(nd, 0);
                        any_active = true;
                        for (const auto& t1 : dA[i][j][u].terms) {
                            const int base = t1.first * static_cast<int>(n2);
                            int64_t c1 = sign_uv * t1.second;
                            for (const auto& t2 : dB[j][k][v].terms) {
                                dense[m_pos][mt[base + t2.first]] += c1 * t2.second;
                            }
                        }
                    }
                }
            }
            if (!any_active) continue;
            bool has_nz = false;
            for (int c = 0; c < 15; ++c) {
                if (dense[c].empty()) continue;
                for (size_t idx = 0; idx < nd; ++idx) {
                    int64_t val = mod_pos(dense[c][idx], p);
                    if (val != 0) {
                        M[i][k].comp[c].push_back({static_cast<int>(idx), val});
                        has_nz = true;
                    }
                }
            }
            if (has_nz) M[i][k].deg = d_ik;
        }
    }

    // Precompute disjoint 2-form x 2-form -> 4-form transitions.
    struct Wedge22 {
        int c1, c2, c4, sign;
    };
    std::vector<Wedge22> w22;
    for (int c1 = 0; c1 < 15; ++c1) {
        int m1 = ext.masks_by_deg[2][c1];
        for (int c2 = 0; c2 < 15; ++c2) {
            int m2 = ext.masks_by_deg[2][c2];
            if ((m1 & m2) != 0) continue;
            int m4 = m1 | m2;
            w22.push_back({c1, c2, ext.mask_pos[m4], ext.sgn[m1][m2]});
        }
    }

    // 5. Compute M2 = M ^ M: r x r matrix of 4-forms (15 masks in ext.masks_by_deg[4]).
    //    M2[i][k] has homogeneous polynomial degree 8 + a_i - a_k in [0..16], and only pairs with
    //    M[k][i] (degree 4 + a_k - a_i in [0..8]), so relevant M2[i][k] satisfy 4 <= deg <= 12!
    struct Form4Entry {
        int deg = -1;
        std::array<std::vector<std::pair<int, int64_t>>, 15> comp;
    };
    std::vector<std::vector<Form4Entry>> M2(r, std::vector<Form4Entry>(r));
    for (int i = 0; i < r; ++i) {
        for (int k = 0; k < r; ++k) {
            if (M[k][i].deg == -1) continue;  // Only needed when M[k][i] != 0 for Tr(M2 ^ M)!
            int d_ik = 8 + a_shift[i] - a_shift[k];
            if (d_ik < 0 || d_ik > 12) continue;
            size_t nd = cache.bases[d_ik].mons.size();
            std::array<std::vector<int64_t>, 15> dense;
            bool any_active = false;
            for (int j = 0; j < r; ++j) {
                if (M[i][j].deg == -1 || M[j][k].deg == -1) continue;
                int d1 = M[i][j].deg;
                int d2 = M[j][k].deg;
                const auto& mt = cache.get_mul(d1, d2);
                size_t n2 = cache.bases[d2].mons.size();
                for (const auto& tr : w22) {
                    const auto& v1 = M[i][j].comp[tr.c1];
                    const auto& v2 = M[j][k].comp[tr.c2];
                    if (v1.empty() || v2.empty()) continue;
                    if (dense[tr.c4].empty()) dense[tr.c4].assign(nd, 0);
                    any_active = true;
                    for (const auto& t1 : v1) {
                        const int base = t1.first * static_cast<int>(n2);
                        int64_t c1 = tr.sign * t1.second;
                        for (const auto& t2 : v2) {
                            dense[tr.c4][mt[base + t2.first]] += c1 * t2.second;
                        }
                    }
                }
            }
            if (!any_active) continue;
            bool has_nz = false;
            for (int c = 0; c < 15; ++c) {
                if (dense[c].empty()) continue;
                for (size_t idx = 0; idx < nd; ++idx) {
                    int64_t val = mod_pos(dense[c][idx], p);
                    if (val != 0) {
                        M2[i][k].comp[c].push_back({static_cast<int>(idx), val});
                        has_nz = true;
                    }
                }
            }
            if (has_nz) M2[i][k].deg = d_ik;
        }
    }

    // 6. Compute Tr(M2 ^ M) in S_12 and multiply by -(2 / 6!) = -(1 / 360) mod p.
    const size_t n12 = cache.bases[12].mons.size();
    std::vector<int64_t> tr_poly(n12, 0);
    std::array<std::pair<int, int>, 15> comp42;
    for (int c4 = 0; c4 < 15; ++c4) {
        int m4 = ext.masks_by_deg[4][c4];
        int m2 = 63 ^ m4;
        comp42[c4] = {ext.mask_pos[m2], ext.sgn[m4][m2]};
    }
    for (int i = 0; i < r; ++i) {
        for (int k = 0; k < r; ++k) {
            if (M2[i][k].deg == -1 || M[k][i].deg == -1) continue;
            int d1 = M2[i][k].deg;
            int d2 = M[k][i].deg;
            const auto& mt = cache.get_mul(d1, d2);
            size_t n2 = cache.bases[d2].mons.size();
            for (int c4 = 0; c4 < 15; ++c4) {
                int c2 = comp42[c4].first;
                int sgn42 = comp42[c4].second;
                const auto& v1 = M2[i][k].comp[c4];
                const auto& v2 = M[k][i].comp[c2];
                if (v1.empty() || v2.empty()) continue;
                for (const auto& t1 : v1) {
                    const int base = t1.first * static_cast<int>(n2);
                    int64_t c1 = sgn42 * t1.second;
                    for (const auto& t2 : v2) {
                        tr_poly[mt[base + t2.first]] += c1 * t2.second;
                    }
                }
            }
        }
    }

    int64_t scale = mod_pos(-mod_inv(360, p), p);
    for (size_t idx = 0; idx < n12; ++idx) {
        tr_poly[idx] = mod_pos((tr_poly[idx] % p) * scale, p);
    }
    return tr_poly;
}

// Fast RREF reducer for Jac(F)_{12} (4752 generator rows x 6188 cols).
struct Jac12Reducer {
    int64_t p = 0;
    size_t n12 = 0;
    std::vector<int> pivot_for_col;
    std::vector<std::vector<std::pair<int, int64_t>>> pivot_rows;  // tail after pivot col (monic)
    std::vector<int> basis_cols;                                   // non-pivot columns of R(F)_12

    void build(const HomPoly& F, int64_t prime, MonTableCache& cache) {
        p = prime;
        n12 = cache.bases[12].mons.size();
        pivot_for_col.assign(n12, -1);
        pivot_rows.clear();

        std::array<HomPoly, 6> dF;
        for (int v = 0; v < 6; ++v) dF[v] = partial_deriv(F, v, p, cache);

        const auto& mt = cache.get_mul(7, 5);
        size_t n7 = cache.bases[7].mons.size();
        size_t n5 = cache.bases[5].mons.size();

        std::vector<int64_t> work(n12, 0);
        for (int v = 0; v < 6; ++v) {
            if (dF[v].deg == -1) continue;
            for (size_t m7 = 0; m7 < n7; ++m7) {
                std::fill(work.begin(), work.end(), 0);
                const int base = static_cast<int>(m7 * n5);
                for (const auto& t : dF[v].terms) {
                    work[mt[base + t.first]] = t.second;
                }
                for (size_t col = 0; col < n12; ++col) {
                    int64_t val = work[col] % p;
                    if (val == 0) continue;
                    int r_idx = pivot_for_col[col];
                    if (r_idx != -1) {
                        for (const auto& tail : pivot_rows[r_idx]) {
                            work[tail.first] -= val * tail.second;
                        }
                        work[col] = 0;
                    } else {
                        val = mod_pos(val, p);
                        int64_t inv = mod_inv(val, p);
                        std::vector<std::pair<int, int64_t>> row_tail;
                        for (size_t k = col + 1; k < n12; ++k) {
                            int64_t c = mod_pos(work[k], p);
                            if (c != 0) row_tail.push_back({static_cast<int>(k), (c * inv) % p});
                        }
                        pivot_for_col[col] = static_cast<int>(pivot_rows.size());
                        pivot_rows.push_back(std::move(row_tail));
                        break;
                    }
                }
            }
        }
        basis_cols.clear();
        for (size_t col = 0; col < n12; ++col) {
            if (pivot_for_col[col] == -1) basis_cols.push_back(static_cast<int>(col));
        }
    }

    std::vector<int64_t> reduce(const std::vector<int64_t>& poly12) const {
        std::vector<int64_t> work = poly12;
        for (size_t col = 0; col < n12; ++col) {
            int64_t val = work[col] % p;
            if (val == 0) {
                work[col] = 0;
                continue;
            }
            int r_idx = pivot_for_col[col];
            if (r_idx != -1) {
                for (const auto& tail : pivot_rows[r_idx]) {
                    work[tail.first] -= val * tail.second;
                }
                work[col] = 0;
            } else {
                work[col] = mod_pos(val, p);
            }
        }
        std::vector<int64_t> out;
        out.reserve(basis_cols.size());
        for (int col : basis_cols) out.push_back(mod_pos(work[col], p));
        return out;
    }
};
static const JsonVal& find_challenge(const JsonVal& root, const std::string& cid) {
    const auto& arr = root.at("challenges").arr;
    for (const auto& ch : arr) {
        if (ch.at("challenge_id").s == cid) return ch;
    }
    throw std::runtime_error("Challenge ID not found: " + cid);
}

static void parse_and_sum_blocks(
    const JsonVal& blocks_arr,
    const HomPoly& F,
    int64_t p,
    MonTableCache& cache,
    const Exterior6& ext,
    std::vector<int64_t>& P_sum_out,
    int& total_rank_out
) {
    if (blocks_arr.type != JsonVal::ARR || blocks_arr.arr.empty()) {
        throw std::runtime_error("blocks must be a non-empty JSON array");
    }
    if (blocks_arr.arr.size() > 256) {
        throw std::runtime_error("Too many blocks (max 256)");
    }
    const size_t n12 = cache.bases[12].mons.size();
    P_sum_out.assign(n12, 0);
    total_rank_out = 0;

    for (size_t b_idx = 0; b_idx < blocks_arr.arr.size(); ++b_idx) {
        const auto& blk = blocks_arr.arr[b_idx];
        int64_t w = mod_pos(blk.at("weight").i, p);
        if (w == 0) throw std::runtime_error("Block weight cannot be 0 mod p");
        int r = static_cast<int>(blk.at("rank").i);
        const auto& jA = blk.at("A").arr;
        const auto& jB = blk.at("B").arr;
        if (static_cast<int>(jA.size()) != r || static_cast<int>(jB.size()) != r) {
            throw std::runtime_error("Matrix row count does not match rank");
        }
        std::vector<std::vector<HomPoly>> A(r, std::vector<HomPoly>(r));
        std::vector<std::vector<HomPoly>> B(r, std::vector<HomPoly>(r));
        for (int i = 0; i < r; ++i) {
            if (static_cast<int>(jA[i].arr.size()) != r || static_cast<int>(jB[i].arr.size()) != r) {
                throw std::runtime_error("Matrix col count does not match rank");
            }
            for (int j = 0; j < r; ++j) {
                A[i][j] = make_hom_poly(parse_raw_poly(jA[i].arr[j]), p, cache, "A_entry");
                B[i][j] = make_hom_poly(parse_raw_poly(jB[i].arr[j]), p, cache, "B_entry");
            }
        }
        std::vector<int64_t> kl = verify_and_compute_block_kl(F, r, A, B, p, cache, ext);
        for (size_t idx = 0; idx < n12; ++idx) {
            P_sum_out[idx] = (P_sum_out[idx] + w * kl[idx]) % p;
        }
        total_rank_out += r;
    }
}
// ---------------------------------------------------------------------------------------------
// hlab additions (w2_t3): generalized Macaulay quotient tower for p < 65536, parity-graded
// dimensions, normal forms, Hessian multiplication ranks, kernels and binary matrix dumps.
// ---------------------------------------------------------------------------------------------

static std::array<int, 32> macaulay_h() {
    std::array<int, 32> h{};
    h[0] = 1;
    for (int step = 0; step < 6; ++step) {
        std::array<int, 32> nxt{};
        for (int d0 = 0; d0 < 32; ++d0)
            for (int j = 0; j <= 4 && d0 + j < 32; ++j) nxt[d0 + j] += h[d0];
        h = nxt;
    }
    return h;
}

struct Tower2 {
    int64_t p = 0;
    int maxd = 25;
    std::array<int, 32> dim_R{};
    std::map<int, std::vector<int>> basis;   // degree -> monomial indices in S_d forming basis of R_d
    std::map<int, std::vector<uint16_t>> C;  // degree -> nd x r_d normal form matrix
    std::set<int> keep;
    bool aborted_singular = false;

    void build(const HomPoly& F, int64_t prime, const MonTableCache& cache, int max_deg, const std::set<int>& keep_degs) {
        if (prime < 256) build_impl<uint8_t, int32_t>(F, prime, cache, max_deg, keep_degs);
        else build_impl<uint16_t, int64_t>(F, prime, cache, max_deg, keep_degs);
    }

    template <class PivT, class AccT>
    void build_impl(const HomPoly& F, int64_t prime, const MonTableCache& cache, int max_deg, const std::set<int>& keep_degs) {
        p = prime;
        maxd = max_deg;
        keep = keep_degs;
        if (p >= 65536) throw std::runtime_error("Tower2 requires p < 65536");
        auto h_mac = macaulay_h();
        std::array<HomPoly, 6> dF;
        for (int v = 0; v < 6; ++v) dF[v] = partial_deriv(F, v, p, cache);

        const int n5 = static_cast<int>(cache.bases[5].mons.size());
        std::vector<int> piv5(n5, -1);
        std::vector<std::vector<int64_t>> rows5;
        for (int v = 0; v < 6; ++v) {
            std::vector<int64_t> w(n5, 0);
            for (const auto& t : dF[v].terms) w[t.first] = t.second;
            // full reduction against existing RREF rows
            for (int c = 0; c < n5; ++c) {
                int64_t val = mod_pos(w[c], p);
                w[c] = val;
                if (val == 0 || piv5[c] == -1) continue;
                const auto& pr = rows5[piv5[c]];
                for (int k = c; k < n5; ++k) w[k] = mod_pos(w[k] - val * pr[k], p);
            }
            int lead = -1;
            for (int c = 0; c < n5; ++c) if (mod_pos(w[c], p) != 0) { lead = c; break; }
            if (lead == -1) continue;
            int64_t inv = mod_inv(w[lead], p);
            for (int k = 0; k < n5; ++k) w[k] = mod_pos(w[k], p) * inv % p;
            for (auto& er : rows5) {
                int64_t f = er[lead];
                if (f != 0) for (int k = 0; k < n5; ++k) er[k] = mod_pos(er[k] - f * w[k], p);
            }
            piv5[lead] = static_cast<int>(rows5.size());
            rows5.push_back(std::move(w));
        }
        for (int d = 0; d < 5; ++d) dim_R[d] = static_cast<int>(cache.bases[d].mons.size());
        std::vector<int> B_prev;
        for (int c = 0; c < n5; ++c) if (piv5[c] == -1) B_prev.push_back(c);
        int r_prev = static_cast<int>(B_prev.size());
        dim_R[5] = r_prev;
        std::vector<int> col_to_b(n5, -1);
        for (int i = 0; i < r_prev; ++i) col_to_b[B_prev[i]] = i;
        std::vector<uint16_t> C_prev(static_cast<size_t>(n5) * r_prev, 0);
        for (int c = 0; c < n5; ++c) {
            if (piv5[c] == -1) {
                C_prev[static_cast<size_t>(c) * r_prev + col_to_b[c]] = 1;
            } else {
                const auto& pr = rows5[piv5[c]];
                for (int i = 0; i < r_prev; ++i) {
                    int bc = B_prev[i];
                    if (pr[bc] != 0) C_prev[static_cast<size_t>(c) * r_prev + i] = static_cast<uint16_t>(mod_pos(-pr[bc], p));
                }
            }
        }
        if (keep.count(5)) { basis[5] = B_prev; C[5] = C_prev; }
        if (r_prev > h_mac[5]) { aborted_singular = true; for (int d = 6; d <= maxd; ++d) dim_R[d] = -1; return; }

        for (int d = 6; d <= maxd; ++d) {
            const auto& bd = cache.bases[d];
            const auto& bdm1 = cache.bases[d - 1];
            const int nd = static_cast<int>(bd.mons.size());
            if (r_prev == 0) {
                dim_R[d] = 0;
                if (keep.count(d)) { basis[d].clear(); C[d].clear(); }
                continue;
            }
            std::vector<int> s_to_u(nd, -1), U_mons, mul_vb_to_u(6 * r_prev, -1);
            for (int v = 0; v < 6; ++v) {
                for (int j = 0; j < r_prev; ++j) {
                    Mon6 m = bdm1.mons[B_prev[j]];
                    m[v] += 1;
                    int s_idx = bd.index_of(m);
                    if (s_to_u[s_idx] == -1) { s_to_u[s_idx] = static_cast<int>(U_mons.size()); U_mons.push_back(s_idx); }
                    mul_vb_to_u[v * r_prev + j] = s_to_u[s_idx];
                }
            }
            const int W = static_cast<int>(U_mons.size());
            const int max_piv = W - h_mac[d];
            std::vector<int> piv(W, -1);
            std::vector<PivT> piv_mat;
            piv_mat.reserve(static_cast<size_t>(std::max(1, max_piv)) * W);
            int num_pivs = 0;
            std::vector<int> first_v(nd, -1), first_m0(nd, -1);
            for (int mi = 0; mi < nd; ++mi) {
                const Mon6& m = bd.mons[mi];
                for (int v = 0; v < 6; ++v) if (m[v] != 0) { Mon6 sub = m; sub[v] -= 1; first_v[mi] = v; first_m0[mi] = bdm1.index_of(sub); break; }
            }
            int stride = (nd > 1) ? static_cast<int>((uint64_t(nd) * 618033988ULL / 1000000000ULL) | 1ULL) : 1;
            while (nd > 1 && std::gcd(stride, nd) != 1) { stride = (stride + 2) % nd; if (stride == 0) stride = 1; }
            std::vector<AccT> rw(W, 0);
            for (int si = 0; si < nd && num_pivs < max_piv; ++si) {
                int mi = static_cast<int>((int64_t(si) * stride) % nd);
                const Mon6& m = bd.mons[mi];
                int v0 = first_v[mi];
                int m0 = first_m0[mi];
                for (int v = v0 + 1; v < 6 && num_pivs < max_piv; ++v) {
                    if (m[v] == 0) continue;
                    Mon6 sub = m; sub[v] -= 1;
                    int sub_idx = bdm1.index_of(sub);
                    std::fill(rw.begin(), rw.end(), 0);
                    const uint16_t* r0 = &C_prev[static_cast<size_t>(m0) * r_prev];
                    const uint16_t* r1 = &C_prev[static_cast<size_t>(sub_idx) * r_prev];
                    const int* map0 = &mul_vb_to_u[v0 * r_prev];
                    const int* map1 = &mul_vb_to_u[v * r_prev];
                    for (int j = 0; j < r_prev; ++j) {
                        if (r0[j]) rw[map0[j]] += r0[j];
                        if (r1[j]) rw[map1[j]] -= r1[j];
                    }
                    for (int col = 0; col < W; ++col) {
                        int64_t val = rw[col] % p;
                        if (val == 0) continue;
                        if (val < 0) val += p;
                        int pid = piv[col];
                        if (pid != -1) {
                            const PivT* pr = &piv_mat[static_cast<size_t>(pid) * W];
                            const AccT vv = static_cast<AccT>(val);
                            for (int k = col + 1; k < W; ++k) rw[k] -= vv * static_cast<AccT>(pr[k]);
                            rw[col] = 0;
                        } else {
                            int64_t inv = mod_inv(val, p);
                            size_t off = piv_mat.size();
                            piv_mat.resize(off + W, 0);
                            PivT* dst = &piv_mat[off];
                            dst[col] = 1;
                            for (int k = col + 1; k < W; ++k) {
                                int64_t c = mod_pos(rw[k], p);
                                if (c != 0) dst[k] = static_cast<PivT>((c * inv) % p);
                            }
                            piv[col] = num_pivs++;
                            break;
                        }
                    }
                }
            }
            std::vector<int> B_W, B_cur;
            for (int col = 0; col < W; ++col) if (piv[col] == -1) { B_W.push_back(col); B_cur.push_back(U_mons[col]); }
            int r_cur = static_cast<int>(B_W.size());
            dim_R[d] = r_cur;
            if (r_cur > h_mac[d]) { aborted_singular = true; for (int d2 = d + 1; d2 <= maxd; ++d2) dim_R[d2] = -1; return; }
            if (r_cur == 0) { r_prev = 0; B_prev.clear(); C_prev.clear(); if (keep.count(d)) { basis[d].clear(); C[d].clear(); } continue; }
            std::vector<int> w_to_b(W, -1);
            for (int i = 0; i < r_cur; ++i) w_to_b[B_W[i]] = i;
            unsigned n_thr = std::max(1u, std::min(12u, std::thread::hardware_concurrency()));
            std::vector<uint16_t> W_map(static_cast<size_t>(W) * r_cur, 0);
            {
                std::vector<std::thread> pool;
                for (unsigned tid = 0; tid < n_thr; ++tid) {
                    int ib = static_cast<int>((uint64_t(tid) * r_cur) / n_thr);
                    int ie = static_cast<int>((uint64_t(tid + 1) * r_cur) / n_thr);
                    if (ib >= ie) continue;
                    pool.emplace_back([&, ib, ie]() {
                        const int ch = ie - ib;
                        std::vector<AccT> acc(ch, 0);
                        for (int col = W - 1; col >= 0; --col) {
                            if (piv[col] == -1) {
                                int bp = w_to_b[col];
                                if (bp >= ib && bp < ie) W_map[static_cast<size_t>(col) * r_cur + bp] = 1;
                            } else {
                                const PivT* pr = &piv_mat[static_cast<size_t>(piv[col]) * W];
                                std::fill(acc.begin(), acc.end(), 0);
                                for (int k = col + 1; k < W; ++k) {
                                    AccT pk = static_cast<AccT>(pr[k]);
                                    if (pk == 0) continue;
                                    const uint16_t* sm = &W_map[static_cast<size_t>(k) * r_cur + ib];
                                    for (int c = 0; c < ch; ++c) acc[c] -= pk * static_cast<AccT>(sm[c]);
                                }
                                uint16_t* dst = &W_map[static_cast<size_t>(col) * r_cur + ib];
                                for (int c = 0; c < ch; ++c) dst[c] = static_cast<uint16_t>(mod_pos(acc[c], p));
                            }
                        }
                    });
                }
                for (auto& th : pool) th.join();
            }
            std::vector<uint16_t> C_cur(static_cast<size_t>(nd) * r_cur, 0);
            {
                std::vector<std::thread> pool;
                for (unsigned tid = 0; tid < n_thr; ++tid) {
                    int mb = static_cast<int>((uint64_t(tid) * nd) / n_thr);
                    int me = static_cast<int>((uint64_t(tid + 1) * nd) / n_thr);
                    pool.emplace_back([&, mb, me]() {
                        std::vector<AccT> acc(r_cur, 0);
                        for (int mi = mb; mi < me; ++mi) {
                            int v0 = first_v[mi];
                            int m0 = first_m0[mi];
                            const uint16_t* cp = &C_prev[static_cast<size_t>(m0) * r_prev];
                            const int* map0 = &mul_vb_to_u[v0 * r_prev];
                            std::fill(acc.begin(), acc.end(), 0);
                            for (int j = 0; j < r_prev; ++j) {
                                AccT cv = static_cast<AccT>(cp[j]);
                                if (cv == 0) continue;
                                const uint16_t* wm = &W_map[static_cast<size_t>(map0[j]) * r_cur];
                                for (int i = 0; i < r_cur; ++i) acc[i] += cv * static_cast<AccT>(wm[i]);
                            }
                            uint16_t* dst = &C_cur[static_cast<size_t>(mi) * r_cur];
                            for (int i = 0; i < r_cur; ++i) dst[i] = static_cast<uint16_t>(acc[i] % p);
                        }
                    });
                }
                for (auto& th : pool) th.join();
            }
            if (keep.count(d)) { basis[d] = B_cur; C[d] = C_cur; }
            r_prev = r_cur;
            B_prev = std::move(B_cur);
            C_prev = std::move(C_cur);
        }
    }

    bool smooth() const {
        if (aborted_singular) return false;
        auto h = macaulay_h();
        for (int d = 0; d <= maxd; ++d) if (dim_R[d] != h[d]) return false;
        return maxd >= 25;
    }

    // Normal form of a dense S_d vector in R_d coordinates (requires degree kept).
    std::vector<int64_t> nf(int d, const std::vector<int64_t>& dense, const MonTableCache& cache) const {
        const auto& Cd = C.at(d);
        int r = static_cast<int>(basis.at(d).size());
        size_t nd = cache.bases[d].mons.size();
        std::vector<int64_t> out(r, 0);
        for (size_t m = 0; m < nd; ++m) {
            int64_t c = mod_pos(dense[m], p);
            if (c == 0) continue;
            const uint16_t* row = &Cd[m * r];
            for (int i = 0; i < r; ++i) out[i] += c * row[i];
            if ((m & 1023) == 1023) for (int i = 0; i < r; ++i) out[i] %= p;
        }
        for (int i = 0; i < r; ++i) out[i] = mod_pos(out[i], p);
        return out;
    }
};

// Dense modular rank and left kernel of an (n x m) matrix (rows = vectors). Returns rank; fills kernel rows (in input-row coords).
static int mod_rank_and_left_kernel(std::vector<std::vector<int64_t>> M, int64_t p, std::vector<std::vector<int64_t>>* ker) {
    int n = static_cast<int>(M.size());
    if (n == 0) return 0;
    int m = static_cast<int>(M[0].size());
    // augment with identity to track combinations
    std::vector<std::vector<int64_t>> T;
    if (ker) { T.assign(n, std::vector<int64_t>(n, 0)); for (int i = 0; i < n; ++i) T[i][i] = 1; }
    int rank = 0;
    std::vector<int> row_of_rank;
    for (int col = 0; col < m && rank < n; ++col) {
        int sel = -1;
        for (int i = rank; i < n; ++i) if (mod_pos(M[i][col], p) != 0) { sel = i; break; }
        if (sel == -1) continue;
        std::swap(M[sel], M[rank]);
        if (ker) std::swap(T[sel], T[rank]);
        int64_t inv = mod_inv(M[rank][col], p);
        for (int k = 0; k < m; ++k) M[rank][k] = mod_pos(M[rank][k], p) * inv % p;
        if (ker) for (int k = 0; k < n; ++k) T[rank][k] = mod_pos(T[rank][k], p) * inv % p;
        for (int i = 0; i < n; ++i) {
            if (i == rank) continue;
            int64_t f = mod_pos(M[i][col], p);
            if (f == 0) continue;
            for (int k = 0; k < m; ++k) M[i][k] = mod_pos(M[i][k] - f * M[rank][k], p);
            if (ker) for (int k = 0; k < n; ++k) T[i][k] = mod_pos(T[i][k] - f * T[rank][k], p);
        }
        ++rank;
    }
    if (ker) { ker->clear(); for (int i = rank; i < n; ++i) ker->push_back(T[i]); }
    return rank;
}

static std::vector<int64_t> dense_from_poly(const HomPoly& P, const MonTableCache& cache, int d) {
    std::vector<int64_t> v(cache.bases[d].mons.size(), 0);
    for (const auto& kv : P.terms) v[kv.first] = kv.second;
    return v;
}

// Hessian multiplication matrix H_P : R_6 -> R_18 (rows indexed by basis of R_6).
static std::vector<std::vector<int64_t>> hessian_matrix(const Tower2& T, const std::vector<int64_t>& P12_dense, MonTableCache& cache) {
    std::vector<int64_t> Pr = T.nf(12, P12_dense, cache);
    const auto& B12 = T.basis.at(12);
    const auto& B6 = T.basis.at(6);
    const auto& C18 = T.C.at(18);
    int r18 = static_cast<int>(T.basis.at(18).size());
    const auto& mt = cache.get_mul(6, 12);
    size_t n12 = cache.bases[12].mons.size();
    std::vector<std::pair<int, int64_t>> Ps;
    for (size_t i = 0; i < Pr.size(); ++i) if (Pr[i] != 0) Ps.push_back({B12[i], Pr[i]});
    std::vector<std::vector<int64_t>> H(B6.size(), std::vector<int64_t>(r18, 0));
    for (size_t a = 0; a < B6.size(); ++a) {
        auto& row = H[a];
        int base = B6[a] * static_cast<int>(n12);
        int cnt = 0;
        for (const auto& tp : Ps) {
            int m18 = mt[base + tp.first];
            const uint16_t* cr = &C18[static_cast<size_t>(m18) * r18];
            for (int i = 0; i < r18; ++i) row[i] += tp.second * cr[i];
            if (++cnt == 2000) { cnt = 0; for (int i = 0; i < r18; ++i) row[i] %= T.p; }
        }
        for (int i = 0; i < r18; ++i) row[i] = mod_pos(row[i], T.p);
    }
    return H;
}

// ---------------------------------------------------------------------------------------
// Wave 3d: the annihilator-ideal pencil.
//
// Let K = Ann(P)_6 = left kernel of H_P : R_6 -> R_18.  The degree 12 piece of the inverse system
// of the ideal generated by K is
//
//     N'  =  { Q in R_12 :  g Q = 0 in R_18  for every g in K } ,
//
// which contains the span of the individual atom classes P_a whenever Ann(P)_6 equals the
// intersection of the Ann(P_a)_6.  `ann12_space` returns a basis of N' in R_12 coordinates.
// For one g in K the condition on Q is the 426 row block  Q |-> nf_18(g Q), and the blocks are
// stacked and reduced one g at a time with an early stop once the rank stops moving.
// ---------------------------------------------------------------------------------------
struct RrefAcc {
    int64_t p = 0;
    int ncol = 0;
    std::vector<std::vector<int64_t>> rows;  // reduced rows, rows[i] has pivot at piv[i]
    std::vector<int> piv;

    void init(int64_t prime, int n) { p = prime; ncol = n; }

    // Adds one row; returns true when the rank grew.
    bool add(std::vector<int64_t> v) {
        for (size_t i = 0; i < rows.size(); ++i) {
            int64_t c = mod_pos(v[piv[i]], p);
            if (c == 0) continue;
            const auto& r = rows[i];
            for (int k = piv[i]; k < ncol; ++k) v[k] = mod_pos(v[k] - c * r[k], p);
        }
        int j = -1;
        for (int k = 0; k < ncol; ++k) if (mod_pos(v[k], p) != 0) { j = k; break; }
        if (j < 0) return false;
        int64_t inv = mod_inv(mod_pos(v[j], p), p);
        for (int k = j; k < ncol; ++k) v[k] = mod_pos(v[k], p) * inv % p;
        for (size_t i = 0; i < rows.size(); ++i) {
            int64_t c = mod_pos(rows[i][j], p);
            if (c == 0) continue;
            for (int k = j; k < ncol; ++k) rows[i][k] = mod_pos(rows[i][k] - c * v[k], p);
        }
        rows.push_back(std::move(v));
        piv.push_back(j);
        // keep rows sorted by pivot so `add` stays a genuine reduced form
        for (int i = static_cast<int>(rows.size()) - 1; i > 0 && piv[i] < piv[i - 1]; --i) {
            std::swap(rows[i], rows[i - 1]);
            std::swap(piv[i], piv[i - 1]);
        }
        return true;
    }

    int rank() const { return static_cast<int>(rows.size()); }

    std::vector<std::vector<int64_t>> nullspace() const {
        std::vector<char> is_piv(ncol, 0);
        for (int j : piv) is_piv[j] = 1;
        std::vector<std::vector<int64_t>> out;
        for (int f = 0; f < ncol; ++f) {
            if (is_piv[f]) continue;
            std::vector<int64_t> v(ncol, 0);
            v[f] = 1;
            for (size_t i = 0; i < rows.size(); ++i) v[piv[i]] = mod_pos(-rows[i][f], p);
            out.push_back(std::move(v));
        }
        return out;
    }
};

// Deterministic 64 bit generator, so a run is reproducible from (p, seed) alone.
struct Splitmix {
    uint64_t s;
    explicit Splitmix(uint64_t seed) : s(seed) {}
    uint64_t next() {
        uint64_t z = (s += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
};

static std::vector<std::vector<int64_t>> ann12_space(
    const Tower2& T, MonTableCache& cache,
    const std::vector<std::vector<int64_t>>& K6in,  // rows in R_6 coordinates
    int max_gens, int* rank_out, int* gens_used,
    int stale_limit = 12, uint64_t seed = 20270102ULL, bool randomize = true,
    std::vector<int>* progress = nullptr) {
    // The reduced row echelon rows of the kernel are sparse and structured, so the ideal they
    // generate in degree 12 can be strictly smaller than the ideal generated by all of K.
    // Generic combinations avoid that, which is what separates a correct dim N' from an
    // artefact of the basis; `randomize = false` keeps the echelon rows for control runs.
    std::vector<std::vector<int64_t>> K6;
    if (randomize && !K6in.empty()) {
        Splitmix rg(seed ^ static_cast<uint64_t>(T.p));
        int want = max_gens > 0 ? max_gens + 4 : static_cast<int>(K6in.size());
        int n = static_cast<int>(K6in.size());
        int cols = static_cast<int>(K6in[0].size());
        for (int t = 0; t < want; ++t) {
            std::vector<int64_t> row(cols, 0);
            for (int i = 0; i < n; ++i) {
                int64_t c = static_cast<int64_t>(rg.next() % static_cast<uint64_t>(T.p));
                if (!c) continue;
                for (int k = 0; k < cols; ++k) row[k] = mod_pos(row[k] + c * K6in[i][k], T.p);
            }
            K6.push_back(std::move(row));
        }
    } else {
        K6 = K6in;
    }
    const auto& B6 = T.basis.at(6);
    const auto& B12 = T.basis.at(12);
    const auto& C18 = T.C.at(18);
    int r18 = static_cast<int>(T.basis.at(18).size());
    int r12 = static_cast<int>(B12.size());
    const auto& mt = cache.get_mul(6, 12);
    size_t n12 = cache.bases[12].mons.size();
    RrefAcc acc;
    acc.init(T.p, r12);
    int used = 0, stale = 0;
    for (const auto& krow : K6) {
        if (max_gens > 0 && used >= max_gens) break;
        // g as a sparse degree 6 polynomial supported on the R_6 basis monomials
        std::vector<std::pair<int, int64_t>> gs;
        for (size_t a = 0; a < krow.size(); ++a) {
            int64_t c = mod_pos(krow[a], T.p);
            if (c) gs.push_back({B6[a], c});
        }
        if (gs.empty()) continue;
        ++used;
        // column j of the condition block is nf_18(g * m_j); we add its rows (indexed by R_18)
        std::vector<std::vector<int64_t>> blk(r18, std::vector<int64_t>(r12, 0));
        for (int j = 0; j < r12; ++j) {
            int m12 = B12[j];
            std::vector<int64_t> acc18(r18, 0);
            int cnt = 0;
            for (const auto& tp : gs) {
                int m18 = mt[static_cast<size_t>(tp.first) * n12 + m12];
                const uint16_t* cr = &C18[static_cast<size_t>(m18) * r18];
                for (int i = 0; i < r18; ++i) acc18[i] += tp.second * cr[i];
                if (++cnt == 2000) { cnt = 0; for (int i = 0; i < r18; ++i) acc18[i] %= T.p; }
            }
            for (int i = 0; i < r18; ++i) blk[i][j] = mod_pos(acc18[i], T.p);
        }
        int before = acc.rank();
        for (int i = 0; i < r18; ++i) {
            acc.add(std::move(blk[i]));
            if (acc.rank() == r12) break;
        }
        if (progress) progress->push_back(acc.rank());
        if (acc.rank() == before) { if (++stale >= stale_limit) break; } else stale = 0;
        if (acc.rank() == r12) break;
    }
    if (rank_out) *rank_out = acc.rank();
    if (gens_used) *gens_used = used;
    return acc.nullspace();
}

static void print_mon(std::ostream& os, const Mon6& m) {
    os << "[" << int(m[0]) << "," << int(m[1]) << "," << int(m[2]) << "," << int(m[3]) << "," << int(m[4]) << "," << int(m[5]) << "]";
}

int main(int argc, char** argv) {
    auto t0 = std::chrono::steady_clock::now();
    try {
        if (argc < 4) {
            std::cerr << "Usage: hlab <mode> <p> <input.json> [out]\n"
                         "  modes: tower | hker | hdump | kl | klmany | nf | ann12\n";
            return 2;
        }
        std::string mode = argv[1];
        int64_t p = std::stoll(argv[2]);
        JsonVal inp = load_json_file(argv[3]);
        std::string outp = (argc >= 5) ? argv[4] : "";
        int maxd = inp.has("maxdeg") ? static_cast<int>(inp.at("maxdeg").i) : 25;
        MonTableCache cache(std::max(maxd, 18));
        HomPoly F = make_hom_poly(parse_raw_poly(inp.at("F_monomials")), p, cache, "F");
        if (F.deg != 6) throw std::runtime_error("F must be a nonzero sextic");
        Exterior6 ext;

        if (mode == "kl") {
            std::vector<int64_t> P_sum;
            int total_rank = 0;
            parse_and_sum_blocks(inp.at("blocks"), F, p, cache, ext, P_sum, total_rank);
            std::cout << "{\"status\":\"OK\",\"total_rank\":" << total_rank << ",\"P_KL_monomials\":[";
            bool first = true;
            for (size_t i = 0; i < P_sum.size(); ++i) {
                if (mod_pos(P_sum[i], p) == 0) continue;
                if (!first) std::cout << ",";
                first = false;
                const Mon6& m = cache.bases[12].mons[i];
                std::cout << "[" << int(m[0]) << "," << int(m[1]) << "," << int(m[2]) << "," << int(m[3]) << "," << int(m[4]) << "," << int(m[5]) << "," << mod_pos(P_sum[i], p) << "]";
            }
            std::cout << "]}\n";
            return 0;
        }

        if (mode == "klmany") {
            // Wave 3e: the Kapustin-Li class of every block separately, reduced modulo Jac(F)_12
            // by ONE Jac12Reducer build, in the same canonical normal form that the acceptance
            // kernel's --compute-kl mode prints (support on the non pivot columns).  Optional
            // "targets" are reduced by the same reducer, so every output vector shares one basis.
            Jac12Reducer jac12;
            jac12.build(F, p, cache);
            const auto& barr = inp.at("blocks").arr;
            std::vector<std::vector<int64_t>> reds;
            std::vector<int> ranks;
            for (const auto& blk : barr) {
                int r = static_cast<int>(blk.at("rank").i);
                const auto& jA = blk.at("A").arr;
                const auto& jB = blk.at("B").arr;
                std::vector<std::vector<HomPoly>> A(r, std::vector<HomPoly>(r));
                std::vector<std::vector<HomPoly>> B(r, std::vector<HomPoly>(r));
                for (int i = 0; i < r; ++i)
                    for (int j = 0; j < r; ++j) {
                        A[i][j] = make_hom_poly(parse_raw_poly(jA[i].arr[j]), p, cache, "A_entry");
                        B[i][j] = make_hom_poly(parse_raw_poly(jB[i].arr[j]), p, cache, "B_entry");
                    }
                auto kl = verify_and_compute_block_kl(F, r, A, B, p, cache, ext);
                reds.push_back(jac12.reduce(kl));
                ranks.push_back(r);
            }
            std::vector<std::vector<int64_t>> treds;
            if (inp.has("targets")) {
                for (const auto& tj : inp.at("targets").arr) {
                    HomPoly Q = make_hom_poly(parse_raw_poly(tj), p, cache, "target");
                    std::vector<int64_t> dv(cache.bases[12].mons.size(), 0);
                    if (Q.deg != -1) { if (Q.deg != 12) throw std::runtime_error("target degree"); dv = dense_from_poly(Q, cache, 12); }
                    treds.push_back(jac12.reduce(dv));
                }
            }
            auto emit = [&](std::ostream& os, const std::vector<int64_t>& red) {
                os << "[";
                bool first = true;
                for (size_t i = 0; i < jac12.basis_cols.size(); ++i) {
                    if (red[i] == 0) continue;
                    if (!first) os << ",";
                    first = false;
                    const Mon6& m = cache.bases[12].mons[jac12.basis_cols[i]];
                    os << "[" << int(m[0]) << "," << int(m[1]) << "," << int(m[2]) << "," << int(m[3])
                       << "," << int(m[4]) << "," << int(m[5]) << "," << red[i] << "]";
                }
                os << "]";
            };
            std::ostringstream os;
            os << "{\"status\":\"OK\",\"dim_R12\":" << jac12.basis_cols.size() << ",\"ranks\":[";
            for (size_t i = 0; i < ranks.size(); ++i) os << (i ? "," : "") << ranks[i];
            os << "],\"classes\":[";
            for (size_t i = 0; i < reds.size(); ++i) { if (i) os << ","; emit(os, reds[i]); }
            os << "],\"targets\":[";
            for (size_t i = 0; i < treds.size(); ++i) { if (i) os << ","; emit(os, treds[i]); }
            auto ms = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::steady_clock::now() - t0).count();
            os << "],\"elapsed_ms\":" << ms << "}\n";
            std::cout << os.str();
            return 0;
        }

        std::set<int> keep = {6, 12, 18};
        Tower2 T;
        T.build(F, p, cache, maxd, keep);
        bool sm = T.smooth();
        auto h = macaulay_h();
        std::ostringstream js;
        js << "{\"status\":\"OK\",\"p\":" << p << ",\"maxdeg\":" << maxd << ",\"smooth\":" << (sm ? "true" : "false") << ",\"dims\":[";
        for (int d = 0; d <= maxd; ++d) js << (d ? "," : "") << T.dim_R[d];
        js << "]";
        if (T.aborted_singular) { std::cout << js.str() << ",\"aborted_singular\":true}\n"; return 1; }
        // parity-graded dims for degrees 6, 12, 18 with respect to parity_vars (default 3,4,5)
        std::vector<int> pv = {3, 4, 5};
        if (inp.has("parity_vars")) { pv.clear(); for (const auto& x : inp.at("parity_vars").arr) pv.push_back(static_cast<int>(x.i)); }
        js << ",\"parity_vars\":[";
        for (size_t i = 0; i < pv.size(); ++i) js << (i ? "," : "") << pv[i];
        js << "],\"parity_dims\":{";
        bool firstd = true;
        for (int d : {6, 12, 18}) {
            if (!T.basis.count(d)) continue;
            std::map<int, int> cnt;
            for (int mi : T.basis.at(d)) {
                const Mon6& m = cache.bases[d].mons[mi];
                int key = 0;
                for (size_t i = 0; i < pv.size(); ++i) key |= ((m[pv[i]] & 1) << i);
                cnt[key]++;
            }
            js << (firstd ? "" : ",") << "\"" << d << "\":{";
            firstd = false;
            bool fk = true;
            for (auto& kv : cnt) { js << (fk ? "" : ",") << "\"" << kv.first << "\":" << kv.second; fk = false; }
            js << "}";
        }
        js << "}";

        if (mode == "tower") {
            auto ms = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::steady_clock::now() - t0).count();
            std::cout << js.str() << ",\"elapsed_ms\":" << ms << "}\n";
            return sm ? 0 : 1;
        }

        if (mode == "nf") {
            // input "polys": list of {deg, monomials}; output R_deg coordinates (only deg in {6,12,18})
            js << ",\"nf\":[";
            const auto& arr = inp.at("polys").arr;
            for (size_t k = 0; k < arr.size(); ++k) {
                int d = static_cast<int>(arr[k].at("deg").i);
                HomPoly Q = make_hom_poly(parse_raw_poly(arr[k].at("monomials")), p, cache, "nfpoly");
                std::vector<int64_t> dv(cache.bases[d].mons.size(), 0);
                if (Q.deg != -1) { if (Q.deg != d) throw std::runtime_error("nf degree mismatch"); dv = dense_from_poly(Q, cache, d); }
                auto r = T.nf(d, dv, cache);
                js << (k ? "," : "") << "[";
                for (size_t i = 0; i < r.size(); ++i) js << (i ? "," : "") << r[i];
                js << "]";
            }
            js << "],\"basis\":{";
            bool fb = true;
            for (int d : {6, 12, 18}) {
                js << (fb ? "" : ",") << "\"" << d << "\":[";
                fb = false;
                const auto& B = T.basis.at(d);
                for (size_t i = 0; i < B.size(); ++i) { if (i) js << ","; print_mon(js, cache.bases[d].mons[B[i]]); }
                js << "]";
            }
            js << "}";
            auto ms = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::steady_clock::now() - t0).count();
            std::cout << js.str() << ",\"elapsed_ms\":" << ms << "}\n";
            return 0;
        }

        if (mode == "ann12") {
            // Wave 3d: blind recovery of the span of the individual atom classes.
            // Input: F_monomials, P_list with exactly one degree 12 class, optional max_gens.
            // Output JSON carries N' in R_12 coordinates plus the R_12 basis monomials; the
            // binary output (if a path is given) is an hdump holding C6 then H_P then H_Q for
            // every N' basis element, in the same layout that mode hdump writes.
            if (!sm) throw std::runtime_error("F is not certified smooth; refusing ann12");
            const auto& Plist = inp.at("P_list").arr;
            if (Plist.size() != 1) throw std::runtime_error("ann12 needs exactly one P");
            int max_gens = inp.has("max_gens") ? static_cast<int>(inp.at("max_gens").i) : 12;
            int stale_limit = inp.has("stale_limit") ? static_cast<int>(inp.at("stale_limit").i) : 12;
            uint64_t seed = inp.has("seed") ? static_cast<uint64_t>(inp.at("seed").i) : 20270102ULL;
            bool randomize = inp.has("randomize") ? inp.at("randomize").b : true;
            HomPoly P = make_hom_poly(parse_raw_poly(Plist[0]), p, cache, "P");
            std::vector<int64_t> Pd(cache.bases[12].mons.size(), 0);
            if (P.deg != -1) { if (P.deg != 12) throw std::runtime_error("P must have degree 12"); Pd = dense_from_poly(P, cache, 12); }
            auto HP = hessian_matrix(T, Pd, cache);
            std::vector<std::vector<int64_t>> K6;
            int hrank = mod_rank_and_left_kernel(HP, p, &K6);
            int cond_rank = 0, gens_used = 0;
            std::vector<int> progress;
            auto NP = ann12_space(T, cache, K6, max_gens, &cond_rank, &gens_used,
                                  stale_limit, seed, randomize, &progress);
            int dump_limit = inp.has("dump_limit") ? static_cast<int>(inp.at("dump_limit").i) : 256;
            bool emit_basis = !inp.has("emit_nprime") || inp.at("emit_nprime").b;
            const auto& B12 = T.basis.at(12);
            int r12 = static_cast<int>(B12.size());
            js << ",\"hessian_rank\":" << hrank << ",\"ann6_dim_R6\":" << K6.size()
               << ",\"r12\":" << r12 << ",\"cond_rank\":" << cond_rank
               << ",\"gens_used\":" << gens_used << ",\"nprime_dim\":" << NP.size();
            js << ",\"rank_progress\":[";
            for (size_t i = 0; i < progress.size(); ++i) js << (i ? "," : "") << progress[i];
            js << "]";
            int ndump = static_cast<int>(NP.size()) <= dump_limit ? static_cast<int>(NP.size()) : 0;
            js << ",\"dumped\":" << ndump;
            if (!emit_basis) NP.resize(static_cast<size_t>(ndump));
            js << ",\"basis12\":[";
            for (int i = 0; i < r12; ++i) { if (i) js << ","; print_mon(js, cache.bases[12].mons[B12[i]]); }
            js << "],\"nprime\":[";
            for (size_t i = 0; i < NP.size(); ++i) {
                js << (i ? "," : "") << "[";
                for (int j = 0; j < r12; ++j) js << (j ? "," : "") << NP[i][j];
                js << "]";
            }
            js << "]";
            if (!outp.empty()) {
                std::ofstream bout(outp, std::ios::binary);
                int32_t hdr[4] = {static_cast<int32_t>(p), static_cast<int32_t>(T.basis.at(6).size()),
                                  static_cast<int32_t>(T.basis.at(18).size()),
                                  static_cast<int32_t>(1 + ndump)};
                bout.write(reinterpret_cast<const char*>(hdr), sizeof(hdr));
                const auto& C6 = T.C.at(6);
                bout.write(reinterpret_cast<const char*>(C6.data()), C6.size() * sizeof(uint16_t));
                auto dump_one = [&](const std::vector<int64_t>& Q12) {
                    auto H = hessian_matrix(T, Q12, cache);
                    std::vector<uint16_t> buf;
                    buf.reserve(H.size() * H[0].size());
                    for (auto& row : H) for (auto x : row) buf.push_back(static_cast<uint16_t>(x));
                    bout.write(reinterpret_cast<const char*>(buf.data()), buf.size() * sizeof(uint16_t));
                };
                dump_one(Pd);
                for (int qi = 0; qi < ndump; ++qi) {
                    const auto& q = NP[qi];
                    std::vector<int64_t> dv(cache.bases[12].mons.size(), 0);
                    for (int j = 0; j < r12; ++j) if (q[j]) dv[B12[j]] = mod_pos(q[j], p);
                    dump_one(dv);
                }
            }
            auto ms = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::steady_clock::now() - t0).count();
            std::cout << js.str() << ",\"elapsed_ms\":" << ms << "}\n";
            return 0;
        }

        if (mode == "hker" || mode == "hdump") {
            if (!sm) throw std::runtime_error("F is not certified smooth; refusing Hessian computation");
            const auto& Plist = inp.at("P_list").arr;
            bool want_ker = inp.has("kernel") && inp.at("kernel").b;
            std::ofstream bout;
            if (mode == "hdump") {
                if (outp.empty()) throw std::runtime_error("hdump needs output path");
                bout.open(outp, std::ios::binary);
                // header: p, r6, r18, count; then C6 (462 x r6) as uint16; then each H as r6 x r18 uint16
                int32_t hdr[4] = {static_cast<int32_t>(p), static_cast<int32_t>(T.basis.at(6).size()), static_cast<int32_t>(T.basis.at(18).size()), static_cast<int32_t>(Plist.size())};
                bout.write(reinterpret_cast<const char*>(hdr), sizeof(hdr));
                const auto& C6 = T.C.at(6);
                bout.write(reinterpret_cast<const char*>(C6.data()), C6.size() * sizeof(uint16_t));
            }
            js << ",\"results\":[";
            for (size_t k = 0; k < Plist.size(); ++k) {
                HomPoly P = make_hom_poly(parse_raw_poly(Plist[k]), p, cache, "P");
                std::vector<int64_t> Pd(cache.bases[12].mons.size(), 0);
                if (P.deg != -1) { if (P.deg != 12) throw std::runtime_error("P must have degree 12"); Pd = dense_from_poly(P, cache, 12); }
                auto H = hessian_matrix(T, Pd, cache);
                auto Pr = T.nf(12, Pd, cache);
                int nzr = 0;
                for (auto x : Pr) if (x) ++nzr;
                std::vector<std::vector<int64_t>> K;
                int rk = mod_rank_and_left_kernel(H, p, want_ker ? &K : nullptr);
                js << (k ? "," : "") << "{\"rank\":" << rk << ",\"P_nonzero_R12\":" << nzr;
                if (want_ker) {
                    js << ",\"kernel\":[";
                    for (size_t i = 0; i < K.size(); ++i) {
                        js << (i ? "," : "") << "[";
                        for (size_t j = 0; j < K[i].size(); ++j) js << (j ? "," : "") << K[i][j];
                        js << "]";
                    }
                    js << "]";
                }
                js << "}";
                if (mode == "hdump") {
                    std::vector<uint16_t> buf;
                    buf.reserve(H.size() * H[0].size());
                    for (auto& row : H) for (auto x : row) buf.push_back(static_cast<uint16_t>(x));
                    bout.write(reinterpret_cast<const char*>(buf.data()), buf.size() * sizeof(uint16_t));
                }
            }
            js << "],\"basis6\":[";
            const auto& B6 = T.basis.at(6);
            for (size_t i = 0; i < B6.size(); ++i) { if (i) js << ","; print_mon(js, cache.bases[6].mons[B6[i]]); }
            js << "]";
            auto ms = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::steady_clock::now() - t0).count();
            std::cout << js.str() << ",\"elapsed_ms\":" << ms << "}\n";
            return 0;
        }
        throw std::runtime_error("Unknown mode: " + mode);
    } catch (const std::exception& ex) {
        std::cout << "{\"status\":\"FAIL\",\"error\":\"" << ex.what() << "\"}\n";
        return 1;
    }
}

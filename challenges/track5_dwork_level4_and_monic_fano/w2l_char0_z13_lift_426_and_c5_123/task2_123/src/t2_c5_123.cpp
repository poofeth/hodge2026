// t2_c5_123.cpp
// Wave 2j Thread 5j, Task 2_123.
// Classification and exhaustive test of C_5 / D_5 stable complete
// intersections of type (1,2,3) on Guillera's member F_{5/3} of the Dwork
// pencil in P^5,
//
//   F = sum_{j=0}^{5} x_j^6 - 10 x_0 x_1 x_2 x_3 x_4 x_5.
//
// The monomial / restriction / graded-membership machinery in t2_core.hpp and
// t2_core_impl.inc is carried over verbatim from the Wave 2i Thread 5i task2
// package (shapes (1,2,2) and (2,2,2)); everything else is new.
//
// Build:  c++ -std=c++20 -O3 -pthread -Isrc src/t2_c5_123.cpp -o .build_cache/t2_c5_123
// Run:    ./.build_cache/t2_c5_123 --mode default --json data/t2_123_default.json

#include "t2_core.hpp"
#include "t2_core_impl.inc"
#include "t2_123_engine.hpp"

#include <atomic>
#include <chrono>
#include <map>
#include <mutex>
#include <set>
#include <sstream>
#include <thread>

using namespace t2;
using namespace t2j;

// ---------------------------------------------------------------------------
struct J {
    std::ostringstream o;
    bool first = true;
    void key(const std::string& k) {
        if (!first) o << ",";
        first = false;
        o << "\"" << k << "\":";
    }
    void kv(const std::string& k, long long v) { key(k); o << v; }
    void kv(const std::string& k, const std::string& v) {
        key(k);
        o << "\"";
        for (char c : v) {
            if (c == '"' || c == '\\') o << '\\';
            o << c;
        }
        o << "\"";
    }
    void kb(const std::string& k, bool v) { key(k); o << (v ? "true" : "false"); }
    void raw(const std::string& k, const std::string& v) { key(k); o << v; }
};

static std::vector<std::string> g_fail;
static std::mutex g_mx;
static void CHECK(bool ok, const std::string& what) {
    if (!ok) {
        std::lock_guard<std::mutex> lk(g_mx);
        g_fail.push_back(what);
        std::fprintf(stderr, "[FAIL] %s\n", what.c_str());
    }
}
static std::vector<int> AW() {
    return std::vector<int>(amb_wt().begin(), amb_wt().end());
}

// ---------------------------------------------------------------------------
// 3125 * F over the integers (exact)
// ---------------------------------------------------------------------------
static std::vector<long long> build_3125F_int() {
    const MonTab& T6 = MT(6, 6);
    std::vector<long long> F(T6.size(), 0);
    static const long long fct[13] = {1,    1,     2,      6,       24,       120,     720,
                                      5040, 40320, 362880, 3628800, 39916800, 479001600};
    {
        std::array<int, 6> m{};
        m[0] = 6;
        F[T6.idx.at(mon_key(m, 6))] += 3125;
    }
    const MonTab& T5 = MT(5, 6);
    for (int i = 0; i < T5.size(); ++i) {
        const auto& c = T5.mons[i];
        if ((c[1] + 2 * c[2] + 3 * c[3] + 4 * c[4]) % 5) continue;
        long long mult = fct[6];
        for (int k = 0; k < 5; ++k) mult /= fct[c[k]];
        std::array<int, 6> m{};
        for (int k = 0; k < 5; ++k) m[1 + k] = c[k];
        F[T6.idx.at(mon_key(m, 6))] += mult;
    }
    std::array<int, 5> perm = {0, 1, 2, 3, 4};
    do {
        int inv = 0;
        for (int a = 0; a < 5; ++a)
            for (int b = a + 1; b < 5; ++b)
                if (perm[a] > perm[b]) ++inv;
        std::array<int, 6> m{};
        m[0] = 1;
        for (int r = 0; r < 5; ++r) m[1 + ((perm[r] - r + 5) % 5)] += 1;
        F[T6.idx.at(mon_key(m, 6))] += (inv & 1) ? 10 : -10;
    } while (std::next_permutation(perm.begin(), perm.end()));
    return F;
}
static long long coef6(const std::vector<long long>& F, std::array<int, 6> m) {
    return F[MT(6, 6).idx.at(mon_key(m, 6))];
}

// ---------------------------------------------------------------------------
// classification
// ---------------------------------------------------------------------------
struct WType {
    int ltype, wQ, wC, pdim, orbit;
    bool d5;
};
static std::vector<WType> classify(J& js) {
    auto dims = [&](const std::vector<int>& hw, int d) {
        std::array<int, 5> r{};
        const MonTab& T = MT(5, d);
        for (int i = 0; i < T.size(); ++i) r[mon_weight(T.mons[i], hw, 5)]++;
        return r;
    };
    std::vector<WType> out;
    std::ostringstream dimtab;
    dimtab << "[";
    for (int lt = 0; lt <= 4; ++lt) {
        std::vector<int> hw;
        if (lt == 0)
            hw = {0, 1, 2, 3, 4};
        else {
            hw = {0, 0};
            for (int k = 1; k <= 4; ++k)
                if (k != lt) hw.push_back(k);
        }
        auto d1 = dims(hw, 1), d2 = dims(hw, 2), d3 = dims(hw, 3);
        if (lt) dimtab << ",";
        dimtab << "{\"ltype\":" << lt << ",\"S1H\":[" << d1[0] << "," << d1[1] << "," << d1[2]
               << "," << d1[3] << "," << d1[4] << "],\"S2H\":[" << d2[0] << "," << d2[1] << ","
               << d2[2] << "," << d2[3] << "," << d2[4] << "],\"S3H\":[" << d3[0] << "," << d3[1]
               << "," << d3[2] << "," << d3[3] << "," << d3[4] << "]}";
        for (int wQ = 0; wQ < 5; ++wQ)
            for (int wC = 0; wC < 5; ++wC) {
                if (d2[wQ] == 0) continue;
                int nN = d3[wC] - d1[((wC - wQ) % 5 + 5) % 5];
                if (nN <= 0) continue;
                out.push_back({lt, wQ, wC, (lt == 0 ? 1 : 0) + (d2[wQ] - 1) + (nN - 1), -1,
                               lt == 0 && wQ == 0 && wC == 0});
            }
    }
    dimtab << "]";
    auto idx = [&](int lt, int wQ, int wC) {
        for (size_t i = 0; i < out.size(); ++i)
            if (out[i].ltype == lt && out[i].wQ == wQ && out[i].wC == wC) return int(i);
        return -1;
    };
    int norb = 0;
    for (size_t i = 0; i < out.size(); ++i) {
        if (out[i].orbit >= 0) continue;
        int o = norb++;
        for (int mm = 1; mm <= 4; ++mm) {
            int lt2 = out[i].ltype == 0 ? 0 : (out[i].ltype * mm) % 5;
            int j = idx(lt2, (out[i].wQ * mm) % 5, (out[i].wC * mm) % 5);
            CHECK(j >= 0, "multiplier orbit closed");
            if (j >= 0) out[j].orbit = o;
        }
    }
    int nd5 = 0, mn = 999, mx = -1;
    std::map<int, int> hist;
    for (auto& t : out) {
        if (t.d5) ++nd5;
        mn = std::min(mn, t.pdim);
        mx = std::max(mx, t.pdim);
        hist[t.pdim]++;
    }
    js.kv("n_weight_types", (long long)out.size());
    js.kv("n_multiplier_orbits", norb);
    js.kv("n_d5_stable", nd5);
    js.kv("pdim_min", mn);
    js.kv("pdim_max", mx);
    js.raw("weight_dims_of_SdH", dimtab.str());
    {
        std::ostringstream h;
        h << "{";
        bool f = true;
        for (auto& kv : hist) {
            if (!f) h << ",";
            f = false;
            h << "\"" << kv.first << "\":" << kv.second;
        }
        h << "}";
        js.raw("pdim_histogram", h.str());
    }
    CHECK(out.size() == 125, "weight type count is 125");
    CHECK(norb == 32, "multiplier orbit count is 32");
    CHECK(nd5 == 1, "exactly one D_5 stable weight type");
    CHECK(mn == 4 && mx == 9, "parameter dimensions range over 4..9");
    CHECK(hist[8] == 61, "61 types of parameter dimension 8");
    std::ostringstream t;
    t << "[";
    for (size_t i = 0; i < out.size(); ++i) {
        if (i) t << ",";
        t << "{\"ltype\":" << out[i].ltype << ",\"wQ\":" << out[i].wQ << ",\"wC\":" << out[i].wC
          << ",\"pdim\":" << out[i].pdim << ",\"orbit\":" << out[i].orbit
          << ",\"d5\":" << (out[i].d5 ? "true" : "false") << "}";
    }
    t << "]";
    js.raw("weight_types", t.str());
    return out;
}

// ---------------------------------------------------------------------------
// search
// ---------------------------------------------------------------------------
struct Sol {
    std::string lname;
    int wQ, wC;
    std::vector<int> qc, cc, key;
};
static const int CORE_MASK = 0b11110;

struct TypePlan {
    TypeCtx T;
    std::vector<int> qcore, qnon, ccore, cnon;
    std::vector<int> coreFlt, liftFlt, needQ, needC;
    std::vector<int> s1;    // degree-1 monomial indices of weight wC-wQ
    std::vector<int> qs1;   // qs1[a*|s1|+j] = position in cmon of qmon_a * s1_j
};

static TypePlan make_plan(const HModel& H, int wQ, int wC, bool skip_pc3_core) {
    TypePlan P;
    P.T = build_type(H, wQ, wC, all_masks());
    const MonTab& T1 = MT(5, 1);
    const MonTab& T2 = MT(5, 2);
    const MonTab& T3 = MT(5, 3);
    for (size_t a = 0; a < P.T.qmon.size(); ++a)
        ((mon_support(T2.mons[P.T.qmon[a]], 5) & ~CORE_MASK) == 0 ? P.qcore : P.qnon)
            .push_back(int(a));
    for (size_t a = 0; a < P.T.cmon.size(); ++a)
        ((mon_support(T3.mons[P.T.cmon[a]], 5) & ~CORE_MASK) == 0 ? P.ccore : P.cnon)
            .push_back(int(a));
    std::vector<int> cpos(T3.size(), -1);
    for (size_t a = 0; a < P.T.cmon.size(); ++a) cpos[P.T.cmon[a]] = int(a);
    int wd = ((wC - wQ) % 5 + 5) % 5;
    for (int i = 0; i < T1.size(); ++i)
        if (mon_weight(T1.mons[i], H.hw, 5) == wd) P.s1.push_back(i);
    P.qs1.assign(P.T.qmon.size() * std::max<size_t>(P.s1.size(), 1), -1);
    for (size_t a = 0; a < P.T.qmon.size(); ++a)
        for (size_t j = 0; j < P.s1.size(); ++j) {
            std::array<int, 6> mm{};
            for (int t = 0; t < 5; ++t)
                mm[t] = T2.mons[P.T.qmon[a]][t] + T1.mons[P.s1[j]][t];
            P.qs1[a * P.s1.size() + j] = cpos[T3.idx.at(mon_key(mm, 5))];
        }
    for (size_t i = 0; i < P.T.flts.size(); ++i) {
        const Flt& f = P.T.flts[i];
        if (f.tgt.empty()) continue;
        if ((f.mask & ~CORE_MASK) == 0) {
            if (skip_pc3_core && f.dim == 3) continue;  // implied by the full core filter
            P.coreFlt.push_back(int(i));
        } else {
            P.liftFlt.push_back(int(i));
            int nq = 0, nc = 0;
            for (size_t a = 0; a < P.qnon.size(); ++a)
                if (f.qvis[P.qnon[a]]) nq = int(a) + 1;
            for (size_t a = 0; a < P.cnon.size(); ++a)
                if (f.cvis[P.cnon[a]]) nc = int(a) + 1;
            P.needQ.push_back(nq);
            P.needC.push_back(nc);
        }
    }
    return P;
}

// Zero-cost pre-pass.  If some filter Lambda sees no monomial of Q and none of
// C at all, then I|_Lambda = 0 in degree 6 and the condition F|_Lambda = 0 is
// independent of every coefficient: the whole weight type dies for this L.
static bool prepass_dead(const TypePlan& P, const Dense& FH, std::string& where) {
    for (size_t i = 0; i < P.T.flts.size(); ++i) {
        const Flt& f = P.T.flts[i];
        if (f.tgt.empty()) continue;
        bool anyq = false, anyc = false;
        for (size_t a = 0; a < P.T.qmon.size(); ++a)
            if (f.qvis[a] && !f.qm.empty()) anyq = true;
        for (size_t a = 0; a < P.T.cmon.size(); ++a)
            if (f.cvis[a] && !f.cm.empty()) anyc = true;
        if (anyq || anyc) continue;
        for (int j : f.tgt)
            if (FH[j]) { where = f.name; return true; }
    }
    return false;
}

struct CorePass {
    std::vector<int> qc, cc;
};

static void phaseA(const TypePlan& P, const Dense& FH, int p, int nthreads,
                   std::vector<CorePass>& out, long long& nodes) {
    int nq = int(P.T.qmon.size()), nc = int(P.T.cmon.size());
    std::vector<std::vector<int>> qlist;
    {
        qlist.push_back(std::vector<int>(std::max<size_t>(P.qcore.size(), 1), 0));
        if (!P.qcore.empty())
            enum_proj(int(P.qcore.size()), p,
                      [&](std::vector<int>& v) { qlist.push_back(v); });
    }
    std::atomic<long long> nd{0};
    std::mutex mx;
    std::atomic<size_t> next{0};
    auto worker = [&]() {
        std::vector<CorePass> loc;
        long long ln = 0;
        std::vector<int> qc(nq, 0), cc(nc, 0);
        std::vector<RedBasis> rbs(P.coreFlt.size());
        Scratch sc;
        while (true) {
            size_t qi = next.fetch_add(1);
            if (qi >= qlist.size()) break;
            std::fill(qc.begin(), qc.end(), 0);
            for (size_t a = 0; a < P.qcore.size(); ++a) qc[P.qcore[a]] = qlist[qi][a];
            for (size_t i = 0; i < P.coreFlt.size(); ++i)
                build_qcols(P.T.flts[P.coreFlt[i]], qc, p, rbs[i]);
            auto test = [&](std::vector<int>& ccv) {
                std::fill(cc.begin(), cc.end(), 0);
                for (size_t a = 0; a < P.ccore.size(); ++a) cc[P.ccore[a]] = ccv[a];
                for (size_t i = 0; i < P.coreFlt.size(); ++i) {
                    ++ln;
                    if (!member_after(P.T.flts[P.coreFlt[i]], rbs[i], cc, FH, p, sc)) return;
                }
                loc.push_back({qc, cc});
            };
            std::vector<int> z(std::max<size_t>(P.ccore.size(), 1), 0);
            test(z);
            if (!P.ccore.empty()) enum_proj(int(P.ccore.size()), p, test);
        }
        nd += ln;
        std::lock_guard<std::mutex> lk(mx);
        for (auto& c : loc) out.push_back(std::move(c));
    };
    std::vector<std::thread> th;
    for (int i = 0; i < nthreads; ++i) th.emplace_back(worker);
    for (auto& t : th) t.join();
    nodes += nd.load();
}

struct SearchOut {
    long long nodes = 0, leafH = 0;
    std::vector<Sol> sols;
};

static void phaseB(const TypePlan& P, const HModel& H, const std::vector<CorePass>& cores,
                   int p, int nthreads, SearchOut& so, long long cap) {
    int nq = int(P.T.qmon.size()), nc = int(P.T.cmon.size());
    int nqn = int(P.qnon.size()), ncn = int(P.cnon.size());
    std::atomic<size_t> next{0};
    std::atomic<long long> nd{0}, lt{0};
    std::mutex mx;
    int hfi = -1;
    for (size_t i = 0; i < P.T.flts.size(); ++i)
        if (P.T.flts[i].mask == 31) hfi = int(i);
    auto worker = [&]() {
        long long ln = 0, ll = 0;
        std::vector<Sol> loc;
        std::vector<int> qc(nq, 0), cc(nc, 0);
        Scratch sc;
        while (true) {
            size_t ci = next.fetch_add(1);
            if (ci >= cores.size()) break;
            auto doQ = [&](const std::vector<int>& qv) {
                qc = cores[ci].qc;
                for (int a = 0; a < nqn; ++a) qc[P.qnon[a]] = qv[a];
                bool anyQ = false;
                for (int v : qc)
                    if (v) anyQ = true;
                if (!anyQ) return;  // Q = 0 is dominated by every nonzero Q
                std::vector<RedBasis> rbs(P.liftFlt.size());
                for (size_t i = 0; i < P.liftFlt.size(); ++i)
                    build_qcols(P.T.flts[P.liftFlt[i]], qc, p, rbs[i]);
                // RREF of Q * S_1^{(wC-wQ)} inside the cmon basis, for dedup
                RedBasis U;
                U.clear(nc);
                for (size_t j = 0; j < P.s1.size(); ++j) {
                    std::vector<int> row(nc, 0);
                    for (size_t a = 0; a < P.T.qmon.size(); ++a) {
                        if (!qc[a]) continue;
                        int k = P.qs1[a * P.s1.size() + j];
                        if (k >= 0) row[k] = addm(row[k], qc[a], p);
                    }
                    U.add(row, p);
                }
                std::vector<int> cv(std::max(ncn, 1), 0);
                std::function<void(int)> rec = [&](int depth) {
                    if (ln > cap) return;
                    cc = cores[ci].cc;
                    for (int a = 0; a < ncn; ++a) cc[P.cnon[a]] = cv[a];
                    for (size_t i = 0; i < P.liftFlt.size(); ++i) {
                        if (P.needC[i] > depth) continue;
                        if (int(P.liftFlt[i]) == hfi && depth < ncn) continue;
                        ++ln;
                        if (int(P.liftFlt[i]) == hfi) ++ll;
                        if (!member_after(P.T.flts[P.liftFlt[i]], rbs[i], cc, H.FH, p, sc))
                            return;
                    }
                    if (depth == ncn) {
                        bool anyC = false;
                        for (int v : cc)
                            if (v) anyC = true;
                        if (!anyC) return;
                        std::vector<int> k = cc;
                        U.reduce(k, p);
                        int lead = -1;
                        for (int i2 = 0; i2 < nc; ++i2)
                            if (k[i2]) { lead = i2; break; }
                        if (lead >= 0) {
                            int iv = invm(k[lead], p);
                            for (int& v : k) v = mulm(v, iv, p);
                        }
                        loc.push_back({H.name, P.T.wQ, P.T.wC, qc, cc, k});
                        return;
                    }
                    for (int v = 0; v < p; ++v) {
                        cv[depth] = v;
                        rec(depth + 1);
                    }
                    cv[depth] = 0;
                };
                rec(0);
            };
            if (nqn == 0) {
                std::vector<int> z(1, 0);
                doQ(z);
            } else {
                bool corez = true;
                for (int v : cores[ci].qc)
                    if (v) corez = false;
                std::vector<int> qv(nqn, 0);
                if (!corez) {
                    std::function<void(int)> r2 = [&](int d) {
                        if (d == nqn) {
                            doQ(qv);
                            return;
                        }
                        for (int v = 0; v < p; ++v) {
                            qv[d] = v;
                            r2(d + 1);
                        }
                        qv[d] = 0;
                    };
                    r2(0);
                } else
                    enum_proj(nqn, p, [&](std::vector<int>& v) { doQ(v); });
            }
        }
        nd += ln;
        lt += ll;
        std::lock_guard<std::mutex> lk(mx);
        for (auto& s : loc) so.sols.push_back(std::move(s));
    };
    std::vector<std::thread> th;
    for (int i = 0; i < nthreads; ++i) th.emplace_back(worker);
    for (auto& t : th) t.join();
    so.nodes += nd.load();
    so.leafH += lt.load();
}

struct SearchResult {
    long long nodes = 0, leafH = 0;
    std::vector<Sol> sols;
    std::string per_type, per_um;
    long long distinct_ideals = 0;
};

static void run_search(const Dense& G6, int p, int nthreads, bool do_um, SearchResult& R) {
    std::ostringstream tj;
    tj << "[";
    bool tfirst = true;
    HModel Hcore = make_H_weight0(G6, 1, 0, p);
    // every weight-zero L gives the same H coordinate weights (0,1,2,3,4), so
    // the filter tables and the core analysis are shared across all p+1 of them
    std::vector<HModel> Hs;
    for (int li = 0; li <= p; ++li) {
        int s = (li < p) ? 1 : 0, t = (li < p) ? li : 1;
        Hs.push_back(make_H_weight0(G6, s, t, p));
    }
    for (int wQ = 0; wQ < 5; ++wQ)
        for (int wC = 0; wC < 5; ++wC) {
            TypePlan P = make_plan(Hcore, wQ, wC, true);
            std::vector<int> alive;
            std::string pw, pw0;
            for (size_t li = 0; li < Hs.size(); ++li) {
                if (prepass_dead(P, Hs[li].FH, pw))
                    pw0 = pw;
                else
                    alive.push_back(int(li));
            }
            long long nA = 0, nB = 0;
            int nsolt = 0;
            std::vector<CorePass> cores;
            if (!alive.empty()) {
                phaseA(P, Hcore.FH, p, nthreads, cores, nA);
                R.nodes += nA;
                for (int li : alive) {
                    SearchOut so;
                    phaseB(P, Hs[li], cores, p, nthreads, so, 4000000000LL);
                    nB += so.nodes;
                    R.leafH += so.leafH;
                    for (auto& x : so.sols) {
                        R.sols.push_back(x);
                        ++nsolt;
                    }
                }
                R.nodes += nB;
            }
            if (!tfirst) tj << ",";
            tfirst = false;
            tj << "{\"wQ\":" << wQ << ",\"wC\":" << wC << ",\"L_alive\":" << alive.size()
               << ",\"prepass_kill\":\"" << pw0 << "\",\"coreA_nodes\":" << nA
               << ",\"cores_passing\":" << cores.size() << ",\"liftB_nodes\":" << nB
               << ",\"solutions\":" << nsolt << "}";
        }
    tj << "]";
    R.per_type = tj.str();
    std::ostringstream uj;
    uj << "[";
    if (do_um) {
        bool ufirst = true;
        for (int m = 1; m <= 4; ++m) {
            HModel H = make_H_um(G6, m, p);
            long long nm = 0;
            int ns = 0;
            int ndead = 0;
            for (int wQ = 0; wQ < 5; ++wQ)
                for (int wC = 0; wC < 5; ++wC) {
                    TypePlan P = make_plan(H, wQ, wC, true);
                    std::string pw;
                    if (prepass_dead(P, H.FH, pw)) {
                        ++ndead;
                        continue;
                    }
                    std::vector<CorePass> cores;
                    long long nA = 0;
                    phaseA(P, H.FH, p, nthreads, cores, nA);
                    SearchOut so;
                    phaseB(P, H, cores, p, nthreads, so, 4000000000LL);
                    nm += nA + so.nodes;
                    R.leafH += so.leafH;
                    for (auto& x : so.sols) {
                        R.sols.push_back(x);
                        ++ns;
                    }
                }
            R.nodes += nm;
            if (!ufirst) uj << ",";
            ufirst = false;
            uj << "{\"m\":" << m << ",\"prepass_dead_types\":" << ndead
               << ",\"nodes\":" << nm << ",\"solutions\":" << ns << "}";
        }
    }
    uj << "]";
    R.per_um = uj.str();
    std::set<std::string> ids;
    for (auto& s : R.sols) {
        std::ostringstream k;
        k << s.lname << "|" << s.wQ << "|" << s.wC << "|";
        for (int v : s.qc) k << v << ",";
        k << "|";
        for (int v : s.key) k << v << ",";
        ids.insert(k.str());
    }
    R.distinct_ideals = (long long)ids.size();
}

// Targeted run of the identical pipeline on one H model and one weight type,
// used by the planted controls.
struct OneOut {
    long long coreA_nodes = 0, liftB_nodes = 0, leafH = 0;
    size_t cores_passing = 0;
    std::vector<Sol> sols;
    long long distinct_ideals = 0;
    bool needle_found = false;
};
static bool prop(const std::vector<int>& a, const std::vector<int>& b, int p) {
    // is a a nonzero scalar multiple of b?
    int t = 0;
    for (size_t i = 0; i < a.size(); ++i)
        if (b[i]) { t = mulm(a[i], invm(b[i], p), p); break; }
    if (!t) return false;
    for (size_t i = 0; i < a.size(); ++i)
        if (a[i] != mulm(t, b[i], p)) return false;
    return true;
}

static void run_search_one(const Dense& G6, int p, int nthreads, const HModel& H, int wQ,
                           int wC, OneOut& O, long long cap,
                           const std::vector<Dense>* needle = nullptr) {
    TypePlan P = make_plan(H, wQ, wC, true);
    std::vector<int> nq, ncv;
    if (needle) {
        Sub S;
        S.nv = 5;
        S.basis = H.hb;
        S.wt = H.hw;
        Dense rq = restrict_form((*needle)[1], 2, S, p);
        Dense rc = restrict_form((*needle)[2], 3, S, p);
        for (int a : P.T.qmon) nq.push_back(rq[a]);
        for (int a : P.T.cmon) ncv.push_back(rc[a]);
    }
    std::vector<CorePass> cores;
    phaseA(P, H.FH, p, nthreads, cores, O.coreA_nodes);
    O.cores_passing = cores.size();
    SearchOut so;
    phaseB(P, H, cores, p, nthreads, so, cap);
    O.liftB_nodes = so.nodes;
    O.leafH = so.leafH;
    O.sols = so.sols;
    std::set<std::string> ids;
    for (auto& x : O.sols) {
        std::ostringstream k;
        for (int v : x.qc) k << v << ",";
        k << "|";
        for (int v : x.key) k << v << ",";
        ids.insert(k.str());
    }
    O.distinct_ideals = (long long)ids.size();
    if (needle) {
        int nc = int(P.T.cmon.size());
        for (auto& x : O.sols) {
            if (!prop(x.qc, nq, p)) continue;
            RedBasis U;
            U.clear(nc);
            for (size_t j = 0; j < P.s1.size(); ++j) {
                std::vector<int> row(nc, 0);
                for (size_t a = 0; a < P.T.qmon.size(); ++a) {
                    if (!x.qc[a]) continue;
                    int k2 = P.qs1[a * P.s1.size() + j];
                    if (k2 >= 0) row[k2] = addm(row[k2], x.qc[a], p);
                }
                U.add(row, p);
            }
            std::vector<int> r1 = x.cc, r2 = ncv;
            U.reduce(r1, p);
            U.reduce(r2, p);
            if (prop(r1, r2, p)) { O.needle_found = true; break; }
        }
    }
}

// ---------------------------------------------------------------------------
// the lambda family
// ---------------------------------------------------------------------------
static void set6(Dense& D, int d, std::array<int, 6> m, int v, int p) {
    D[MT(6, d).idx.at(mon_key(m, 6))] = ((v % p) + p) % p;
}
static std::vector<Dense> lambda_ideal(int lam, int p) {
    Dense L(MT(6, 1).size(), 0), Q(MT(6, 2).size(), 0), C(MT(6, 3).size(), 0);
    set6(L, 1, {1, 0, 0, 0, 0, 0}, -5, p);
    set6(L, 1, {0, 1, 0, 0, 0, 0}, 3, p);
    set6(Q, 2, {0, 2, 0, 0, 0, 0}, 3, p);
    set6(Q, 2, {0, 0, 1, 0, 0, 1}, 1, p);
    set6(Q, 2, {0, 0, 0, 1, 1, 0}, 1, p);
    set6(C, 3, {0, 3, 0, 0, 0, 0}, subm(2 % p, mulm(25 % p, lam, p), p), p);
    set6(C, 3, {0, 1, 1, 0, 0, 1}, -3, p);
    set6(C, 3, {0, 1, 0, 1, 1, 0}, -3, p);
    set6(C, 3, {0, 0, 2, 0, 1, 0}, 1, p);
    set6(C, 3, {0, 0, 1, 2, 0, 0}, 1, p);
    set6(C, 3, {0, 0, 0, 1, 0, 2}, 1, p);
    set6(C, 3, {0, 0, 0, 0, 2, 1}, 1, p);
    return {L, Q, C};
}
static int sqrt_mod(int a, int p) {
    a %= p;
    if (a < 0) a += p;
    if (!a) return 0;
    if (powm(a, (p - 1) / 2, p) != 1 % p) return -1;
    for (int x = 1; x < p; ++x)
        if (mulm(x, x, p) == a) return x;
    return -1;
}

// ---------------------------------------------------------------------------
// Koszul rank-8 matrix factorization and det Jac
// ---------------------------------------------------------------------------
static bool koszul_check(const std::vector<Dense>& fs, const std::vector<Dense>& gs,
                         const Dense& F6, int p, J& js) {
    auto neg = [&](const Dense& a) {
        Dense r = a;
        for (auto& v : r) v = v ? p - v : 0;
        return r;
    };
    Dense ng1 = neg(gs[0]), ng2 = neg(gs[1]), ng3 = neg(gs[2]);
    Dense nf1 = neg(fs[0]), nf2 = neg(fs[1]), nf3 = neg(fs[2]);
    const Dense* Am[4][4] = {{nullptr, &fs[0], &fs[1], &fs[2]},
                             {&fs[0], nullptr, &gs[2], &ng2},
                             {&fs[1], &ng3, nullptr, &gs[0]},
                             {&fs[2], &gs[1], &ng1, nullptr}};
    int Ad[4][4] = {{-1, 1, 2, 3}, {1, -1, 3, 4}, {2, 3, -1, 5}, {3, 4, 5, -1}};
    const Dense* Bm[4][4] = {{nullptr, &gs[0], &gs[1], &gs[2]},
                             {&gs[0], nullptr, &nf3, &fs[1]},
                             {&gs[1], &fs[2], nullptr, &nf1},
                             {&gs[2], &nf2, &fs[0], nullptr}};
    int Bd[4][4] = {{-1, 5, 4, 3}, {5, -1, 3, 2}, {4, 3, -1, 1}, {3, 2, 1, -1}};
    bool ok = true;
    int ndeg = 0;
    for (int pass = 0; pass < 2; ++pass) {  // pass 0: A*B, pass 1: B*A
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) {
                std::map<int, Dense> byd;
                for (int k = 0; k < 4; ++k) {
                    const Dense* X = pass ? Bm[i][k] : Am[i][k];
                    const Dense* Y = pass ? Am[k][j] : Bm[k][j];
                    int dx = pass ? Bd[i][k] : Ad[i][k];
                    int dy = pass ? Ad[k][j] : Bd[k][j];
                    if (!X || !Y) continue;
                    int dd = dx + dy;
                    Dense t = smul(*X, dx, *Y, dy, 6, p);
                    auto it = byd.find(dd);
                    if (it == byd.end())
                        byd[dd] = t;
                    else
                        for (size_t z = 0; z < t.size(); ++z)
                            it->second[z] = addm(it->second[z], t[z], p);
                }
                for (auto& kv : byd) {
                    ++ndeg;
                    bool diag6 = (i == j) && (kv.first == 6);
                    for (size_t z = 0; z < kv.second.size(); ++z) {
                        int want = diag6 ? F6[z] : 0;
                        if (kv.second[z] != want) ok = false;
                    }
                }
            }
    }
    js.kb("AB_eq_BA_eq_F_I4", ok);
    js.kv("graded_blocks_checked", ndeg);
    return ok;
}

static Dense det_jac(const std::vector<Dense>& fs, const std::vector<Dense>& gs, int p,
                     int& nterms) {
    const int deg[6] = {1, 5, 2, 4, 3, 3};
    const Dense* rows[6] = {&fs[0], &gs[0], &fs[1], &gs[1], &fs[2], &gs[2]};
    std::vector<std::vector<Dense>> Jm(6, std::vector<Dense>(6));
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) Jm[i][j] = dderiv(*rows[i], deg[i], j, 6, p);
    int tot = 0;
    for (int i = 0; i < 6; ++i) tot += deg[i] - 1;
    std::vector<Dense> acc(64);
    std::vector<char> have(64, 0);
    acc[0] = Dense(MT(6, 0).size(), 0);
    acc[0][0] = 1 % p;
    have[0] = 1;
    int accdeg = 0;
    for (int i = 0; i < 6; ++i) {
        std::vector<Dense> na(64);
        std::vector<char> nh(64, 0);
        int nd = accdeg + deg[i] - 1;
        for (int S = 0; S < 64; ++S) {
            if (!have[S] || __builtin_popcount(S) != i) continue;
            for (int j = 0; j < 6; ++j) {
                if (S & (1 << j)) continue;
                if (is_zero(Jm[i][j])) continue;
                int sign = __builtin_popcount(S >> (j + 1)) & 1;
                Dense t = smul(acc[S], accdeg, Jm[i][j], deg[i] - 1, 6, p);
                int T = S | (1 << j);
                if (!nh[T]) {
                    na[T] = Dense(MT(6, nd).size(), 0);
                    nh[T] = 1;
                }
                if (sign)
                    for (size_t z = 0; z < t.size(); ++z) na[T][z] = subm(na[T][z], t[z], p);
                else
                    for (size_t z = 0; z < t.size(); ++z) na[T][z] = addm(na[T][z], t[z], p);
            }
        }
        acc = std::move(na);
        have = std::move(nh);
        accdeg = nd;
    }
    Dense r = have[63] ? acc[63] : Dense(MT(6, tot).size(), 0);
    nterms = count_terms(r);
    return r;
}

// det Jac modulo the degree-12 part of the Jacobian ideal of G (weight graded)
static bool in_jacobian_ideal(const Dense& dj, const Dense& G6, int p) {
    std::vector<int> vw = AW();
    std::vector<int> rowsIdx = weight_indices(6, 12, vw, 0);
    std::vector<int> rowpos(MT(6, 12).size(), -1);
    for (size_t i = 0; i < rowsIdx.size(); ++i) rowpos[rowsIdx[i]] = int(i);
    RedBasis rb;
    rb.clear(int(rowsIdx.size()));
    for (int v = 0; v < 6; ++v) {
        Dense d = dderiv(G6, 6, v, 6, p);
        if (is_zero(d)) continue;
        int want = (5 - (vw[v] % 5)) % 5;
        std::vector<int> mids = weight_indices(6, 7, vw, want);
        for (int mi : mids) {
            Dense mono(MT(6, 7).size(), 0);
            mono[mi] = 1 % p;
            Dense t = smul(d, 5, mono, 7, 6, p);
            std::vector<int> col(rowsIdx.size(), 0);
            bool bad = false;
            for (int i = 0; i < int(t.size()); ++i)
                if (t[i]) {
                    if (rowpos[i] < 0) bad = true;
                    else col[rowpos[i]] = t[i];
                }
            if (!bad) rb.add(col, p);
        }
    }
    std::vector<int> tg(rowsIdx.size(), 0);
    for (size_t i = 0; i < rowsIdx.size(); ++i) tg[i] = dj[rowsIdx[i]];
    rb.reduce(tg, p);
    for (int v : tg)
        if (v) return false;
    return true;
}

// ---------------------------------------------------------------------------
int main(int argc, char** argv) {
    std::string mode = "default", jsonpath;
    int nthreads = 6;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--mode" && i + 1 < argc)
            mode = argv[++i];
        else if (a == "--json" && i + 1 < argc)
            jsonpath = argv[++i];
        else if (a == "--threads" && i + 1 < argc)
            nthreads = std::max(1, std::min(6, atoi(argv[++i])));
    }
    auto t0 = std::chrono::steady_clock::now();
    init_tables();

    std::vector<int> primes;
    std::set<int> nosearch;
    if (mode == "quick") {
        primes = {11, 41};
        nosearch.insert(41);  // lambda family and Koszul only, no exhaustive search
    } else if (mode == "full")
        primes = {11, 31, 41, 61, 101, 131};
    else
        primes = {11, 31, 41, 61};

    J js;
    js.kv("package", "task2_123");
    js.kv("mode", mode);
    js.kv("seed", "deterministic; Fourier cross-check uses xorshift64 seeded by 0x9E3779B97F4A7C15 ^ p");
    js.kv("target", "F_{5/3} = sum_{j<=5} x_j^6 - 10 prod_j x_j");
    js.kv("threads", nthreads);

    // --- exact integer restriction table ---------------------------------
    {
        auto F = build_3125F_int();
        J r;
        CHECK(coef6(F, {6, 0, 0, 0, 0, 0}) == 3125, "f: x_5^6 coefficient 3125");
        CHECK(coef6(F, {1, 5, 0, 0, 0, 0}) == -10, "f: x_5 u_0^5 coefficient -10");
        CHECK(coef6(F, {0, 6, 0, 0, 0, 0}) == 1, "f: u_0^6 coefficient 1");
        for (int a = 2; a <= 5; ++a) {
            std::array<int, 6> m{};
            m[0] = a;
            m[1] = 6 - a;
            CHECK(coef6(F, m) == 0, "f has no other binary term");
        }
        bool okpl = true;
        for (int k = 1; k <= 4; ++k) {
            std::array<int, 6> m1{}, m2{};
            m1[1] = 1;
            m1[1 + k] = 5;
            m2[0] = 1;
            m2[1 + k] = 5;
            if (coef6(F, m1) != 6 || coef6(F, m2) != -10) okpl = false;
            for (int b = 1; b <= 4; ++b)
                for (int a = 0; a + b <= 6; ++a) {
                    std::array<int, 6> m{};
                    m[0] = a;
                    m[1] = 6 - a - b;
                    m[1 + k] = b;
                    if (coef6(F, m) != 0) okpl = false;
                }
        }
        CHECK(okpl, "plane P(W_0+W_k) restriction is f + 2(3u_0-5x_5)u_k^5");
        struct LN { int k, l, a, b; long long c; };
        LN lns[6] = {{1, 4, 3, 3, 20}, {2, 3, 3, 3, 20}, {1, 2, 2, 4, 15},
                     {2, 4, 2, 4, 15}, {1, 3, 4, 2, 15}, {3, 4, 4, 2, 15}};
        bool okln = true;
        for (auto& L : lns)
            for (int b = 0; b <= 6; ++b) {
                std::array<int, 6> m{};
                m[1 + L.k] = 6 - b;
                m[1 + L.l] = b;
                long long want = (6 - b == L.a && b == L.b) ? L.c : 0;
                if (coef6(F, m) != want) okln = false;
            }
        CHECK(okln, "coordinate line restrictions are 20 u^3v^3 / 15 u^2v^4 / 15 u^4v^2");
        int n16 = 0;
        long long csum = 0;
        for (int i = 0; i < MT(6, 6).size(); ++i) {
            const auto& m = MT(6, 6).mons[i];
            if (m[0] || m[1]) continue;
            if (F[i]) {
                ++n16;
                csum += F[i];
            }
        }
        CHECK(n16 == 16, "16 nonzero weight-0 monomials on P(<u_1..u_4>)");
        CHECK(csum == 820, "their coefficient sum is 820");
        long long Phi = 3125LL * 729 - 10LL * 3 * 3125 + 15625;
        CHECK(Phi == 2200000, "Phi = f(3,5) = 2200000 = 2^6 * 5^5 * 11");
        r.kv("Phi_l", Phi);
        r.kv("n_terms_4space", n16);
        r.kv("coef_sum_4space", csum);
        r.kv("plane_012_obstruction", 2250);
        r.kv("line_obstructions", "15 and 20");
        r.kv("plane_u5_obstruction", "2 (the coefficient of l u_k^5 is 2l)");
        js.raw("restrictions_exact", "{" + r.o.str() + "}");
    }

    // --- classification ----------------------------------------------------
    {
        J c;
        classify(c);
        js.raw("classification", "{" + c.o.str() + "}");
    }

    // --- per prime ---------------------------------------------------------
    std::ostringstream parr;
    parr << "[";
    bool pfirst = true;
    std::vector<Dense> surv_f, surv_g;
    int surv_p = 0;
    Dense surv_F;
    for (int p : primes) {
        if (!pfirst) parr << ",";
        pfirst = false;
        J pj;
        pj.kv("p", p);
        Dense F6 = build_F_fourier(p, 10);
        std::string msg;
        bool cc = cross_check_fourier(F6, p, 10, msg);
        CHECK(cc, "Fourier cross-check at p=" + std::to_string(p));
        pj.kb("fourier_cross_check", cc);
        pj.kb("X_smooth_at_p", !(p == 2 || p == 3 || p == 5 || p == 7 || p == 19));
        int nrts = 0;
        for (int r = 0; r < p; ++r)
            if (!addm(subm(powm(r, 6, p), mulm(10 % p, r, p), p), 5 % p, p)) ++nrts;
        pj.kv("roots_of_r6_10r_5", nrts);

        int s57 = sqrt_mod(57, p);
        J lj;
        lj.kb("sqrt57_in_Fp", s57 >= 0);
        if (s57 >= 0) {
            int inv375 = invm(375 % p, p);
            std::ostringstream la;
            la << "[";
            bool lf = true;
            for (int sg = 0; sg < 2; ++sg) {
                int t = mulm(mulm(28 % p, s57, p), inv375, p);
                int lam = sg ? subm(1 % p, t, p) : addm(1 % p, t, p);
                int v = addm(subm(mulm(3 % p, mulm(lam, lam, p), p), mulm(6 % p, lam, p), p),
                             addm(2 % p, mulm(powm(3, 6, p), invm(powm(5, 6, p), p), p), p), p);
                bool okq = (v == 0);
                CHECK(okq, "lambda root of 3L^2-6L+2+(3/5)^6 at p=" + std::to_string(p));
                auto I = lambda_ideal(lam, p);
                bool stab = true;
                std::vector<int> vw = AW();
                for (int gi = 0; gi < 3; ++gi)
                    for (int i = 0; i < MT(6, gi + 1).size(); ++i)
                        if (I[gi][i] && mon_weight(MT(6, gi + 1).mons[i], vw, 6) != 0)
                            stab = false;
                CHECK(stab, "lambda ideal generators are weight-0 vectors (C_5 and D_5 stable)");
                std::vector<Dense> cof;
                bool mem = graded_member_deg(F6, 6, I, {0, 0, 0}, {1, 2, 3}, 6, vw, p, &cof);
                bool ident = false;
                int nmismatch = 0;
                if (mem) {
                    Dense acc(MT(6, 6).size(), 0);
                    for (int gi = 0; gi < 3; ++gi) {
                        Dense t = smul(I[gi], gi + 1, cof[gi], 5 - gi, 6, p);
                        for (size_t z = 0; z < acc.size(); ++z) acc[z] = addm(acc[z], t[z], p);
                    }
                    for (size_t z = 0; z < acc.size(); ++z)
                        if (acc[z] != F6[z]) ++nmismatch;
                    ident = (nmismatch == 0);
                }
                CHECK(mem && ident,
                      "F in lambda ideal with re-expanded identity at p=" + std::to_string(p));
                if (!lf) la << ",";
                lf = false;
                la << "{\"lambda\":" << lam << ",\"quadratic_ok\":" << (okq ? 1 : 0)
                   << ",\"generators_weight0\":" << (stab ? 1 : 0)
                   << ",\"member\":" << (mem ? 1 : 0)
                   << ",\"identity_coeffs_checked\":" << MT(6, 6).size()
                   << ",\"identity_mismatches\":" << nmismatch << "}";
                if (mem && ident && !surv_p) {
                    surv_p = p;
                    surv_F = F6;
                    surv_f = I;
                    surv_g = cof;
                }
            }
            la << "]";
            lj.raw("members", la.str());
        }
        pj.raw("lambda_family", "{" + lj.o.str() + "}");

        SearchResult R;
        bool did_search = !nosearch.count(p);
        pj.kb("exhaustive_search_run", did_search);
        if (did_search) run_search(F6, p, nthreads, true, R);
        else { R.per_type = "[]"; R.per_um = "[]"; }
        pj.kv("search_nodes", R.nodes);
        pj.kv("search_exact_tests_on_H", R.leafH);
        pj.kv("search_raw_solutions", (long long)R.sols.size());
        pj.kv("search_distinct_ideals", R.distinct_ideals);
        pj.raw("per_type_weight0_L", R.per_type);
        pj.raw("per_um_L", R.per_um);
        std::ostringstream sj;
        sj << "[";
        for (size_t i = 0; i < R.sols.size() && i < 6; ++i) {
            if (i) sj << ",";
            sj << "{\"L\":\"" << R.sols[i].lname << "\",\"wQ\":" << R.sols[i].wQ
               << ",\"wC\":" << R.sols[i].wC << ",\"Q\":[";
            for (size_t a = 0; a < R.sols[i].qc.size(); ++a)
                sj << (a ? "," : "") << R.sols[i].qc[a];
            sj << "],\"C\":[";
            for (size_t a = 0; a < R.sols[i].cc.size(); ++a)
                sj << (a ? "," : "") << R.sols[i].cc[a];
            sj << "]}";
        }
        sj << "]";
        pj.raw("solutions_sample", sj.str());
        long long expraw = (s57 >= 0) ? 2LL * p : 0LL;
        long long expid = (s57 >= 0) ? 2 : 0;
        if (!did_search) { expraw = 0; expid = 0; }
        CHECK(R.sols.size() == (size_t)expraw,
              "raw solution count at p=" + std::to_string(p) + " equals 2p");
        CHECK(R.distinct_ideals == expid,
              "distinct ideal count at p=" + std::to_string(p) + " equals " +
                  std::to_string(expid));
        pj.kv("expected_raw_solutions", expraw);
        pj.kv("expected_distinct_ideals", expid);
        parr << "{" << pj.o.str() << "}";
    }
    parr << "]";
    js.raw("primes", parr.str());

    // --- controls at p = 11 -------------------------------------------------
    {
        int p = 11;
        Dense F6 = build_F_fourier(p, 10);
        std::vector<int> vw = AW();
        std::ostringstream cj;
        cj << "[";
        bool cf = true;
        // A control plants a C_5-stable (1,2,3) ideal, projects F onto the
        // degree-6 weight-0 part of that ideal, and reruns the identical
        // pipeline (same filters, same exact test) on the projected sextic.
        auto one_control = [&](const std::string& name, const std::vector<Dense>& I,
                               const HModel& H, int wL, int wQ, int wC, bool fault) {
            Dense G = ideal_projection(F6, I, {wL, wQ, wC}, {1, 2, 3}, 6, vw, p);
            if (fault) {
                // the unique weight-zero degree-6 monomial with full support,
                // hence invisible on every proper C_5-stable coordinate subspace
                int k = MT(6, 6).idx.at(mon_key({1, 1, 1, 1, 1, 1}, 6));
                G[k] = addm(G[k], 1 % p, p);
            }
            std::vector<Dense> cof;
            bool mem = graded_member_deg(G, 6, I, {wL, wQ, wC}, {1, 2, 3}, 6, vw, p, &cof);
            bool ident = false;
            if (mem) {
                Dense acc(MT(6, 6).size(), 0);
                for (int gi = 0; gi < 3; ++gi) {
                    Dense t = smul(I[gi], gi + 1, cof[gi], 5 - gi, 6, p);
                    for (size_t z = 0; z < acc.size(); ++z) acc[z] = addm(acc[z], t[z], p);
                }
                ident = true;
                for (size_t z = 0; z < acc.size(); ++z)
                    if (acc[z] != G[z]) ident = false;
            }
            HModel HG = H;
            {
                Sub S;
                S.nv = 5;
                S.basis = H.hb;
                S.wt = H.hw;
                HG.FH = restrict_form(G, 6, S, p);
            }
            OneOut O;
            run_search_one(G, p, nthreads, HG, wQ, wC, O, 200000000LL, &I);
            if (!cf) cj << ",";
            cf = false;
            cj << "{\"name\":\"" << name << "\",\"L\":\"" << H.name << "\",\"wQ\":" << wQ
               << ",\"wC\":" << wC << ",\"terms\":" << count_terms(G)
               << ",\"division_identity\":" << ((mem && ident) ? 1 : 0)
               << ",\"coreA_nodes\":" << O.coreA_nodes
               << ",\"cores_passing\":" << O.cores_passing
               << ",\"liftB_nodes\":" << O.liftB_nodes
               << ",\"exact_tests_on_H\":" << O.leafH
               << ",\"raw_solutions\":" << O.sols.size()
               << ",\"distinct_ideals\":" << O.distinct_ideals
               << ",\"planted_ideal_recovered\":" << (O.needle_found ? 1 : 0) << "}";
            if (!fault) {
                CHECK(mem && ident, name + ": planted division identity verified");
                CHECK(O.needle_found, name + ": pipeline recovers the planted ideal");
            } else {
                CHECK(!mem, name + ": fault control is genuinely outside the ideal");
                CHECK(O.sols.empty(), name + ": fault control returns 0 solutions");
                CHECK(!O.needle_found, name + ": fault control does not recover the ideal");
            }
            return O;
        };
        // positive control 1 and its planted fault: L of weight 0, (wQ,wC) = (0,0)
        {
            Dense L(MT(6, 1).size(), 0), Q(MT(6, 2).size(), 0), C(MT(6, 3).size(), 0);
            set6(L, 1, {1, 0, 0, 0, 0, 0}, 1, p);
            set6(L, 1, {0, 1, 0, 0, 0, 0}, 4, p);
            set6(Q, 2, {2, 0, 0, 0, 0, 0}, 1, p);
            set6(Q, 2, {0, 0, 1, 0, 0, 1}, 2, p);
            set6(Q, 2, {0, 0, 0, 1, 1, 0}, 7, p);
            set6(C, 3, {0, 3, 0, 0, 0, 0}, 3, p);
            set6(C, 3, {0, 0, 2, 0, 1, 0}, 5, p);
            set6(C, 3, {0, 0, 1, 2, 0, 0}, 1, p);
            set6(C, 3, {0, 0, 0, 1, 0, 2}, 9, p);
            set6(C, 3, {0, 0, 0, 0, 2, 1}, 4, p);
            HModel H = make_H_weight0(F6, 1, 4, p);
            OneOut a = one_control("ctrl123_w0_00", {L, Q, C}, H, 0, 0, 0, false);
            OneOut b = one_control("fault123_w0_00", {L, Q, C}, H, 0, 0, 0, true);
            CHECK(a.coreA_nodes == b.coreA_nodes,
                  "fault control visits the same Phase A node count");
            CHECK(b.liftB_nodes > 0 && a.liftB_nodes > 0, "both controls did Phase B work");
        }
        // positive control 2: L = u_1, (wQ,wC) = (3,1)
        {
            Dense L(MT(6, 1).size(), 0), Q(MT(6, 2).size(), 0), C(MT(6, 3).size(), 0);
            set6(L, 1, {0, 0, 1, 0, 0, 0}, 1, p);   // u_1,         weight 1
            set6(Q, 2, {1, 0, 0, 0, 1, 0}, 1, p);   // x_5 u_3,     weight 3
            set6(Q, 2, {0, 0, 0, 0, 0, 2}, 2, p);   // u_4^2,       weight 3
            set6(C, 3, {0, 0, 0, 3, 0, 0}, 1, p);   // u_2^3,       weight 1
            set6(C, 3, {0, 0, 0, 0, 1, 2}, 3, p);   // u_3 u_4^2,   weight 1
            set6(C, 3, {1, 0, 0, 1, 0, 1}, 5, p);   // x_5 u_2 u_4, weight 1
            HModel H = make_H_um(F6, 1, p);
            one_control("ctrl123_u1_31", {L, Q, C}, H, 1, 3, 1, false);
        }
        cj << "]";
        js.raw("controls", cj.str());
    }

    // --- Koszul factorization of the survivor ------------------------------
    {
        J kj;
        if (surv_p) {
            kj.kv("p", surv_p);
            kj.kv("deg_f", "1,2,3");
            kj.kv("deg_g", "5,4,3");
            bool ok = koszul_check(surv_f, surv_g, surv_F, surv_p, kj);
            CHECK(ok, "Koszul AB = BA = F I_4 for the survivor");
            int nt = 0;
            Dense dj = det_jac(surv_f, surv_g, surv_p, nt);
            kj.kv("det_jac_terms", nt);
            CHECK(nt > 0, "det Jac of the survivor is nonzero");
            bool inj = in_jacobian_ideal(dj, surv_F, surv_p);
            kj.kb("det_jac_in_jacobian_ideal_deg12", inj);
            CHECK(!inj, "det Jac is not in the degree-12 Jacobian ideal of F");
            kj.kv("socle_degree", 12);
            int cg[3] = {count_terms(surv_g[0]), count_terms(surv_g[1]), count_terms(surv_g[2])};
            std::ostringstream cgs;
            cgs << "[" << cg[0] << "," << cg[1] << "," << cg[2] << "]";
            kj.raw("cofactor_terms", cgs.str());
        } else
            kj.kb("available", false);
        js.raw("koszul", "{" + kj.o.str() + "}");
    }

    auto t1 = std::chrono::steady_clock::now();
    js.kv("wall_ms",
          (long long)std::chrono::duration_cast<std::chrono::milliseconds>(t1 - t0).count());
    js.kv("n_failures", (long long)g_fail.size());
    {
        std::ostringstream f;
        f << "[";
        for (size_t i = 0; i < g_fail.size(); ++i) {
            if (i) f << ",";
            f << "\"" << g_fail[i] << "\"";
        }
        f << "]";
        js.raw("failures", f.str());
    }
    js.kb("all_checks_pass", g_fail.empty());
    std::string out = "{" + js.o.str() + "}\n";
    if (!jsonpath.empty()) {
        FILE* fp = fopen(jsonpath.c_str(), "w");
        if (fp) {
            fputs(out.c_str(), fp);
            fclose(fp);
        }
    }
    fputs(out.c_str(), stdout);
    return g_fail.empty() ? 0 : 1;
}

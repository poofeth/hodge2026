#!/usr/bin/env python3
"""gd_make_enum_lv.py: generates src/gd_enum_lv.cpp from src/gd_enum_w3e.cpp (Wave 3f).

Additions (every one is switched off by default, and with the defaults the program is node for node the Wave 3e
enumerator):
  * the LEVEL RULE [13] (--levels=1, state command LEVELS 1): Theorem 18 of Wave 3f as a pruning rule, see the
    header written into the generated file;
  * planted faults of the level rule (--lvfault=1|2, negative controls);
  * the LEVEL LOCK (state command LOCK z w l, seed files): no new generator of level l for the pair (z, w);
  * mode "lvseeds": many seed states from a file, processed by a thread pool.
The generator works by exact string replacement and refuses to run if a pattern is not found exactly once.
"""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
SRC = HERE / "src" / "gd_enum_w3e.cpp"
DST = HERE / "src" / "gd_enum_lv.cpp"

HEADER = r'''// gd_enum_lv.cpp : GENERATED from src/gd_enum_w3e.cpp by tools/gd_make_enum_lv.py (Wave 3f).  Additions, all off
// by default (with the defaults the search is node for node the search of src/gd_enum_w3e.cpp):
//
// LEVEL RULE [13] (--levels=1 / LEVELS 1).  For two symbols z != w put lev(T) = rho_w(T) - rho_z(T) in Z/6.  A
// power cell of a symbol outside {z, w} keeps lev, a cell of symbol z or w changes it by a nonzero amount.  Hence
// (Theorem 18 of Wave 3f) in every complete repeat-free configuration the generators of one level form a complete
// repeat-free configuration in the other NS - 2 symbols (NS - 1 symbols if z is not an active symbol), the level
// ranks r_lam add up to the rank r, and 2 r_lam <= r.  The rank of a nonempty configuration in k symbols lies in
// the set T_k: T_1 = {1, 2, ..}, T_2 = {2, 3, ..}, T_3 = {4, 6, 7, ..}, T_4 = {8, 12, 14, 15 (only if --t415=1),
// 16, ..}; the gaps 5 in T_3 and 9, 10, 11, 13 in T_4 follow from Theorem 18 itself, and rank 15 in four symbols
// is excluded by the complete four-symbol enumeration of Wave 3f when --t415=0 is given.  A partial state with
// m_lam = max(#rows, #columns) of level lam extends to a configuration of rank <= RMAX only if there are parts
// p_lam in T_k (p_lam = 0 allowed for the empty levels), p_lam >= m_lam, with sum p_lam <= RMAX and
// 2 max p_lam <= sum p_lam.  The rule tests this for every pair {z, w} with w active and prunes otherwise.
//
// LEVEL LOCK (LOCK z w l in state mode and in seed files).  No generator of level l for the pair (z, w) may be
// added.  This is a valid restriction exactly when the seed is known to be a whole level of the configurations
// one is looking for (for instance a connected four-symbol configuration of rank < 16 in the symbols other than
// z, w: a level of rank < 16 is connected, because every four-symbol configuration has rank >= 8).
//
// MODE lvseeds:  gd_enum_lv lvseeds FILE THREADS [--ss=] [--branch=] [--levels=] [--t415=] [--maxnodes=] [--nsym=]
// FILE holds blocks   SEED id RMAX r [LOCK z w l] / R b r0..r5 / C b r0..r5 / F b r0..r5 / END ; every block
// is completed by the full-rules search, output  SEEDRESULT id=.. rmax=.. nodes=.. found=.. capped=.. valid=..
// followed by one line  SEEDCFG id CFG ...  per completion.
//
// ORIGINAL HEADER:
'''

LEVEL_CODE = r'''
// ---- Wave 3f: levels ------------------------------------------------------------------------------------------
static int LEVELS = 0;             // 1: level rule [13] on
static int T4_15 = 1;              // 1: rank 15 is allowed as the rank of a four-symbol level (conservative default)
static int LVFAULT = 0;            // planted faults of the level rule (negative controls): 1: four-symbol levels of
                                   // rank 8 declared impossible; 2: strict doubling bound 2 r_lam < r
static inline int levelOf(const Ty& t, int z, int w) {
    int x = digit(t.rho, w) - digit(t.rho, z);
    return x < 0 ? x + 6 : x;
}
// smallest element of T_k that is >= m (m >= 1); k = number of symbols of the level configurations
static inline int minPart(int k, int m) {
    if (k <= 1) return m;
    if (k == 2) return m < 2 ? 2 : m;
    if (k == 3) return m <= 4 ? 4 : (m <= 6 ? 6 : m);
    if (k == 4) {
        if (m <= 8) return LVFAULT == 1 ? 12 : 8;
        if (m <= 12) return 12;
        if (m <= 14) return 14;
        if (m == 15) return T4_15 ? 15 : 16;
        return m;
    }
    // k >= 5: T_5 inside {16, 24, 28, 30, 31, 32, ..}
    if (m <= 16) return 16;
    if (m <= 24) return 24;
    if (m <= 28) return 28;
    if (m <= 30) return 30;
    return m;
}
static inline bool isPart(int k, int p) { return p >= 1 && minPart(k, p) == p; }
// exists parts p_i >= a_i (i < q, the nonempty levels), p_i in T_k, and further parts in T_k for at most 6 - q
// empty levels, with total <= RMAX and 2 * max <= total ?
static bool levelFeasibleRec(int k, int RMAX, const int* a, int q, int i, int nfree, int sum, int mx) {
    if (sum > RMAX) return false;
    if (i == q) {
        if (LVFAULT == 2 ? 2 * mx < sum : 2 * mx <= sum) return true;
        if (nfree == 0) return false;
        // add one more level with a part p in T_k (ascending; larger parts only help the doubling bound up to mx)
        for (int p = minPart(k, 1); sum + p <= RMAX; ++p) {
            if (!isPart(k, p)) continue;
            if (levelFeasibleRec(k, RMAX, a, q, i, nfree - 1, sum + p, p > mx ? p : mx)) return true;
        }
        return false;
    }
    for (int p = a[i]; sum + p <= RMAX && 2 * p <= RMAX; ++p) {
        if (!isPart(k, p)) continue;
        if (levelFeasibleRec(k, RMAX, a, q, i + 1, nfree, sum + p, p > mx ? p : mx)) return true;
    }
    return false;
}
static bool levelFeasible(int k, int RMAX, int* a, int q) {
    // a[0..q) = minimal admissible parts of the nonempty levels; memoised on the sorted tuple
    std::sort(a, a + q);
    uint64_t key = (uint64_t)k | ((uint64_t)RMAX << 4) | ((uint64_t)T4_15 << 12) | ((uint64_t)LVFAULT << 13);
    for (int i = 0; i < q; ++i) key = key * 131 + (uint64_t)a[i] + 1;
    key = key * 131 + (uint64_t)q;
    static thread_local std::vector<std::pair<uint64_t, bool>> cache;
    for (const auto& pr : cache)
        if (pr.first == key) return pr.second;
    bool ok = levelFeasibleRec(k, RMAX, a, q, 0, 6 - q, 0, 0);
    if (cache.size() < 4096) cache.push_back({key, ok});
    return ok;
}
'''

ENGINE_LEVEL_METHODS = r'''
    // ---- Wave 3f: level lock and level rule ----
    int lockZ = -1, lockW = -1, lockL = 0;
    bool lockedLevel(const Ty& t) const { return lockZ >= 0 && levelOf(t, lockZ, lockW) == lockL; }
    // rule [13]: see the header.  Pairs {z, w}: both active (z < w), or z the first inactive symbol and w active.
    bool levelRuleOk() const {
        int zi = NS < NV ? NS : -1;
        for (int w = 0; w < NS; ++w)
            for (int z = -1; z < w; ++z) {
                int zz = z;
                if (z == -1) { if (zi < 0) continue; zz = zi; }
                int k = (z == -1) ? NS - 1 : NS - 2;
                if (k < 1) continue;
                int cr[6] = {0, 0, 0, 0, 0, 0}, cc[6] = {0, 0, 0, 0, 0, 0};
                for (int i = 0; i < S; ++i) ++cr[levelOf(rows[i], zz, w)];
                for (int j = 0; j < T; ++j) ++cc[levelOf(cols[j], zz, w)];
                int a[6], q = 0;
                for (int l = 0; l < 6; ++l) {
                    int m = cr[l] > cc[l] ? cr[l] : cc[l];
                    if (m) a[q++] = minPart(k, m);
                }
                if (!levelFeasible(k, RMAX, a, q)) return false;
            }
        return true;
    }
'''

LVSEEDS_MODE = r'''
// ---- Wave 3f: many seed states from a file, thread pool ---------------------------------------------------
static int modeLvSeeds(int argc, char** argv) {
    if (argc < 4) fatal("usage: gd_enum_lv lvseeds FILE THREADS [options]");
    std::string path = argv[2];
    int threads = std::atoi(argv[3]);
    MAXNODES = std::strtoull(argOpt(argc, argv, "maxnodes", "0").c_str(), nullptr, 10);
    int ss = std::atoi(argOpt(argc, argv, "ss", "1").c_str());
    int branch = std::atoi(argOpt(argc, argv, "branch", "2").c_str());
    int fault = std::atoi(argOpt(argc, argv, "fault", "0").c_str());
    struct Seed { std::string id; int rmax = 16; int lz = -1, lw = -1, ll = 0; std::vector<Ty> R, C, F; };
    std::vector<Seed> seeds;
    {
        FILE* f = std::fopen(path.c_str(), "r");
        if (!f) fatal("cannot open seed file");
        char buf[4096];
        Seed cur;
        bool open = false;
        while (std::fgets(buf, sizeof buf, f)) {
            std::istringstream in(buf);
            std::string cmd;
            if (!(in >> cmd)) continue;
            if (cmd == "SEED") {
                cur = Seed();
                open = true;
                std::string tok;
                in >> cur.id;
                while (in >> tok) {
                    if (tok == "RMAX") in >> cur.rmax;
                    else if (tok == "LOCK") in >> cur.lz >> cur.lw >> cur.ll;
                    else fatal("bad SEED line");
                }
            } else if (cmd == "R" || cmd == "C" || cmd == "F") {
                if (!open) fatal("type line outside a SEED block");
                int b, r[NV];
                in >> b;
                for (int u = 0; u < NV; ++u) in >> r[u];
                Ty t = makeTy(b, r);
                (cmd == "R" ? cur.R : cmd == "C" ? cur.C : cur.F).push_back(t);
            } else if (cmd == "END") {
                if (!open) fatal("END outside a SEED block");
                seeds.push_back(cur);
                open = false;
            } else fatal("unknown line in seed file: " + cmd);
        }
        std::fclose(f);
    }
    std::mutex mu;
    std::atomic<size_t> next{0};
    uint64_t totNodes = 0, totFound = 0, totCapped = 0, totInvalid = 0;
    uint64_t pruneTot[16] = {0};
    auto t0 = std::chrono::steady_clock::now();
    auto worker = [&]() {
        while (true) {
            size_t k = next.fetch_add(1);
            if (k >= seeds.size()) break;
            const Seed& sd = seeds[k];
            Engine E;
            E.RMAX = sd.rmax;
            E.fault = fault;
            E.ss = ss;
            E.branch = branch;
            E.lockZ = sd.lz; E.lockW = sd.lw; E.lockL = sd.ll;
            bool valid = true;
            for (const Ty& t : sd.R) if (!E.tryAddRow(t)) valid = false;
            for (const Ty& t : sd.C) if (!E.tryAddCol(t)) valid = false;
            for (const Ty& t : sd.F) E.forbiddenRows.push_back(t);
            auto s0 = std::chrono::steady_clock::now();
            if (valid) E.dfsFull();
            double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - s0).count();
            std::set<std::string> uniq(E.found.begin(), E.found.end());
            std::lock_guard<std::mutex> g(mu);
            std::printf("SEEDRESULT id=%s rmax=%d lock=%d,%d,%d nodes=%llu found=%zu capped=%d valid=%d wall_s=%.2f\n", sd.id.c_str(), sd.rmax, sd.lz, sd.lw, sd.ll,
                        (unsigned long long)E.nodes, uniq.size(), E.capped ? 1 : 0, valid ? 1 : 0, el);
            for (auto& s : uniq) std::printf("SEEDCFG %s %s\n", sd.id.c_str(), s.c_str());
            std::fflush(stdout);
            totNodes += E.nodes;
            totFound += uniq.size();
            totCapped += E.capped ? 1 : 0;
            totInvalid += valid ? 0 : 1;
            for (int r = 0; r < 16; ++r) pruneTot[r] += E.pruneCount[r];
        }
    };
    std::vector<std::thread> pool;
    for (int t = 0; t < std::max(1, threads); ++t) pool.emplace_back(worker);
    for (auto& th : pool) th.join();
    double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("PRUNE");
    for (int r = 1; r <= 13; ++r) std::printf(" rule%d=%llu", r, (unsigned long long)pruneTot[r]);
    std::printf("\n");
    std::printf("SUMMARY mode=lvseeds nsym=%d seeds=%zu nodes=%llu found=%llu capped=%llu invalid=%llu ss=%d branch=%d levels=%d t415=%d maxnodes=%llu fault=%d threads=%d wall_s=%.2f\n",
                NS, seeds.size(), (unsigned long long)totNodes, (unsigned long long)totFound, (unsigned long long)totCapped, (unsigned long long)totInvalid, ss, branch, LEVELS, T4_15,
                (unsigned long long)MAXNODES, fault, threads, wall);
    return 0;
}
'''


def rep(text, old, new, count=1):
    n = text.count(old)
    if n != count:
        sys.exit(f"pattern found {n} times (expected {count}): {old[:70]!r}")
    return text.replace(old, new)


def main():
    t = SRC.read_text()
    # header
    t = HEADER + t
    # level helpers after digit()
    dig = "static inline int digit(uint64_t rho, int u) { return (int)((rho >> (8 * (5 - u))) & 0xFF); }\n"
    t = rep(t, dig, dig + LEVEL_CODE)
    # engine members
    anchor = "    bool isForbiddenRow(const Ty& t) const {\n"
    t = rep(t, anchor, ENGINE_LEVEL_METHODS + anchor)
    # lock filters: deficits (row candidates, column candidates)
    t = rep(t, "                        if (isForbiddenRow(R)) continue;\n                        Cand& c = D.c[D.nc];\n",
            "                        if (isForbiddenRow(R)) continue;\n                        if (lockedLevel(R)) continue;\n                        Cand& c = D.c[D.nc];\n")
    t = rep(t, "                        Ty K = addE(rows[i], u, -d);\n                        if (findCol(K) >= 0) continue;\n                        Cand& c = D.c[D.nc];\n",
            "                        Ty K = addE(rows[i], u, -d);\n                        if (findCol(K) >= 0) continue;\n                        if (lockedLevel(K)) continue;\n                        Cand& c = D.c[D.nc];\n")
    # lock filters: demands
    t = rep(t, "                    for (int c = 0; c < D.ncand; ++c) {\n                        Cand& cd = D.c[D.nc];\n                        int seen = adjCol(D.raw[c], cd.adj);\n",
            "                    for (int c = 0; c < D.ncand; ++c) {\n                        if (lockedLevel(D.raw[c])) continue;\n                        Cand& cd = D.c[D.nc];\n                        int seen = adjCol(D.raw[c], cd.adj);\n")
    t = rep(t, "                        if (isForbiddenRow(D.raw[c])) continue;\n                        Cand& cd = D.c[D.nc];\n",
            "                        if (isForbiddenRow(D.raw[c])) continue;\n                        if (lockedLevel(D.raw[c])) continue;\n                        Cand& cd = D.c[D.nc];\n")
    # level rule in evalFull, right after the budget verdicts
    t = rep(t, "        if (verdict) return verdict;\n        // [8], [9] single-sharer demands",
            "        if (verdict) return verdict;\n        if (LEVELS && !levelRuleOk()) return 13;                                // [13] level rule (Wave 3f)\n        // [8], [9] single-sharer demands")
    # options of the enumeration modes
    t = rep(t, "    int fault = std::atoi(argOpt(argc, argv, \"fault\", \"0\").c_str());\n    int ss = std::atoi(argOpt(argc, argv, \"ss\", \"1\").c_str());\n    int branch = std::atoi(argOpt(argc, argv, \"branch\", \"0\").c_str());\n    int progress",
            "    int fault = std::atoi(argOpt(argc, argv, \"fault\", \"0\").c_str());\n    int ss = std::atoi(argOpt(argc, argv, \"ss\", \"1\").c_str());\n    int branch = std::atoi(argOpt(argc, argv, \"branch\", \"0\").c_str());\n    int progress")
    # prune statistics: print rules 1..13
    t = rep(t, "        for (int r = 1; r <= 10; ++r) std::printf(\" rule%d=%llu\", r, (unsigned long long)pruneTot[r]);\n        std::printf(\" demand_branches=%llu\\n\", (unsigned long long)branchDemTot);",
            "        for (int r = 1; r <= 13; ++r) std::printf(\" rule%d=%llu\", r, (unsigned long long)pruneTot[r]);\n        std::printf(\" demand_branches=%llu\\n\", (unsigned long long)branchDemTot);")
    t = rep(t, "    std::printf(\"SUMMARY mode=%s rules=%s rmax=%d nsym=%d maxnodes=%llu",
            "    std::printf(\"LEVELRULE levels=%d t415=%d lvfault=%d\\n\", LEVELS, T4_15, LVFAULT);\n    std::printf(\"SUMMARY mode=%s rules=%s rmax=%d nsym=%d maxnodes=%llu")
    # state mode commands
    t = rep(t, "        else if (cmd == \"MAXNODES\") { in >> MAXNODES; }\n",
            "        else if (cmd == \"MAXNODES\") { in >> MAXNODES; }\n        else if (cmd == \"LEVELS\") { in >> LEVELS; }\n        else if (cmd == \"T415\") { in >> T4_15; }\n        else if (cmd == \"LVFAULT\") { in >> LVFAULT; }\n"
            "        else if (cmd == \"LOCK\") { in >> E.lockZ >> E.lockW >> E.lockL; }\n")
    t = rep(t, "        else if (cmd == \"RESET\") { E.reset(); E.found.clear(); valid = true; }",
            "        else if (cmd == \"RESET\") { E.reset(); E.found.clear(); valid = true; E.lockZ = E.lockW = -1; E.lockL = 0; }")
    # the lvseeds mode and the global options in main
    t = rep(t, "int main(int argc, char** argv) {\n", LVSEEDS_MODE + "\nint main(int argc, char** argv) {\n")
    t = rep(t, "    if (NS < 2 || NS > 6) fatal(\"--nsym out of range\");\n",
            "    if (NS < 2 || NS > 6) fatal(\"--nsym out of range\");\n    LEVELS = std::atoi(argOpt(argc, argv, \"levels\", \"0\").c_str());\n    T4_15 = std::atoi(argOpt(argc, argv, \"t415\", \"1\").c_str());\n    LVFAULT = std::atoi(argOpt(argc, argv, \"lvfault\", \"0\").c_str());\n")
    t = rep(t, "    if (mode == \"state\") return modeState(argc, argv);",
            "    if (mode == \"state\") return modeState(argc, argv);\n    if (mode == \"lvseeds\") { BASE = 1 + NS * (NS - 1) / 2; NPAIRS = NS * (NS - 1) / 2; initPairs(); return modeLvSeeds(argc, argv); }")
    DST.write_text(t)
    print(f"wrote {DST} ({len(t)} bytes)")


if __name__ == "__main__":
    main()

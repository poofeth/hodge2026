// blind426.cpp
// Strictly blind solver: reads only (F in S_6(F_13), P_target in S_12(F_13)) from a text file and
//   stage 1: smoothness R(F)_25 = 0, catalecticant ranks, dim Lie(Aut X), multiplication ranks of
//            P_target on R_0..R_6 (rank(H_P));
//   stage 2: recovers split (1,1,2) quadric surfaces on X over F_13 and F_{13^3}:
//            2A every F_13-point v of X: all F_{13^3}-lines of X through v, quadrics through pairs;
//            2C ruling-line propagation: on every ruling line of every recovered surface, a point with
//               a third line through it reveals a further surface sharing that ruling;
//   stage 3: for each Galois orbit, exact division F = L1 Q1 + L2 Q2 + q G4, 4x4 Koszul MF (F_13 or
//            F_{13^3}) and 12x12 Weil restriction checked symbolically, Kapustin-Li class
//            Tr det d(L1,L2,q,Q1,Q2,G4)/dx projected to R(F)_12 (dim 1751), and the linear system
//            sum_m w_m P_m = P_target solved over F_13 with the residual counted on all 1751 rows.
// Never reads a witness file.
// Usage: blind426 INPUT.txt OUTPUT.json [--threads N]
#include "ff13.hpp"
#include "jacring.hpp"
#include "kl426.hpp"
#include "quadsurf.hpp"
#include "blindline.hpp"
#include "recover426.hpp"

#include <atomic>
#include <chrono>
#include <iostream>
#include <mutex>

using namespace h41;

static std::string key_string(const SurfKey& K) {
    std::ostringstream o;
    for (const auto& row : K.L) for (const auto& x : row) o << x.id() << ".";
    o << "|";
    for (const auto& x : K.q) o << x.id() << ".";
    return o.str();
}

template <class Fn>
static void parallel_for(size_t n, int T, Fn&& f) {
    std::atomic<size_t> next{0};
    std::vector<std::thread> pool;
    for (int t = 0; t < std::max(1, T); ++t)
        pool.emplace_back([&]() { while (true) { size_t i = next.fetch_add(1); if (i >= n) break; f(i); } });
    for (auto& th : pool) th.join();
}

int main(int argc, char** argv) {
    std::cout << std::unitbuf;
    if (argc < 3) { std::cerr << "usage: blind426 INPUT OUTPUT.json [--threads N]\n"; return 2; }
    int threads = default_threads();
    for (int i = 3; i < argc; ++i) if (std::string(argv[i]) == "--threads" && i + 1 < argc) threads = std::stoi(argv[++i]);
    auto t0 = std::chrono::steady_clock::now();
    auto secs = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };
    std::ifstream fin(argv[1]);
    if (!fin) { std::cerr << "cannot open input\n"; return 2; }
    Sextic F{};
    std::vector<int> P(6188, 0);
    int nF = 0; fin >> nF;
    for (int i = 0; i < nF; ++i) { Mon m; int c; for (int k = 0; k < 6; ++k) fin >> m[k]; fin >> c; F[mon_index(m)] = md(c); }
    int nP = 0; fin >> nP;
    for (int i = 0; i < nP; ++i) { Mon m; int c; for (int k = 0; k < 6; ++k) fin >> m[k]; fin >> c; P[mon_index(m)] = md(P[mon_index(m)] + c); }

    // ---- stage 1 --------------------------------------------------------------------------------
    JacobianRing JR;
    bool smooth = JR.build(F);
    std::vector<Term> terms = sextic_terms(F);
    int cat[3]{};
    {
        const int fact[7] = {1, 1, 2, 6, 24, 120, 720};
        for (int d = 1; d <= 3; ++d) {
            std::vector<std::vector<int>> rows;
            for (const auto& a : mons()[d]) {
                std::vector<int> r(mons()[6 - d].size(), 0);
                for (const auto& t : terms) {
                    bool okd = true; Mon rm{}; int mult = t.c;
                    for (int k = 0; k < 6; ++k) { if (t.m[k] < a[k]) { okd = false; break; } rm[k] = t.m[k] - a[k]; mult = md(mult * fact[t.m[k]] * INV13[md(fact[rm[k]])]); }
                    if (okd) r[mon_index(rm)] = md(r[mon_index(rm)] + mult);
                }
                rows.push_back(r);
            }
            cat[d - 1] = rank13(rows);
        }
    }
    int lie = -1;
    {
        std::vector<std::vector<int>> rows;
        for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) {
            std::vector<int> r(462, 0);
            for (const auto& t : terms) if (t.m[i] > 0) { Mon nm = t.m; nm[i] -= 1; nm[j] += 1; int id = mon_index(nm); r[id] = md(r[id] + t.c * t.m[i]); }
            rows.push_back(r);
        }
        lie = 36 - rank13(rows);
    }
    int mult[7]{};
    std::vector<uint8_t> vP;
    if (smooth) {
        vP = JR.project(P, 12);
        for (int d = 0; d <= 6; ++d) mult[d] = JR.mult_rank(vP, 12, d);
    }
    std::cout << "[stage1] smooth=" << smooth << " cat=" << cat[0] << "," << cat[1] << "," << cat[2] << " lie=" << lie << " rank_H_P=" << mult[6] << " (" << secs() << "s)\n";

    // ---- stage 2 --------------------------------------------------------------------------------
    seedport::init_global_monoms();
    seedport::init_interp_grids();
    std::vector<seedport::FTerm> fterms;
    for (const auto& t : terms) fterms.push_back({t.m, t.c});
    {   // initialize the seed routine's lazily built static tables before going multi-threaded
        std::vector<std::array<FP3, 6>> dirs;
        std::array<FP3, 6> v0{}; v0[0] = {1, 0, 0};
        seedport::find_lines_at_point_fp3(fterms, v0, dirs, nullptr);
    }
    std::vector<std::array<int, 6>> pts;
    for (int lead = 0; lead < 6; ++lead) {
        int cnt = 1;
        for (int j = lead + 1; j < 6; ++j) cnt *= 13;
        for (int mask = 0; mask < cnt; ++mask) {
            std::array<int, 6> p{}; p[lead] = 1;
            int tmp = mask;
            for (int j = 5; j > lead; --j) { p[j] = tmp % 13; tmp /= 13; }
            if (eval_terms13(terms, p) == 0) pts.push_back(p);
        }
    }
    // 2A: every F_13-line of X.
    std::vector<std::vector<Vec6>> dirs_at(pts.size());
    parallel_for(pts.size(), threads, [&](size_t i) {
        Vec6 v; for (int k = 0; k < 6; ++k) v[k] = FP3::k(pts[i][k]);
        dirs_at[i] = f13_lines_at(terms, v);
    });
    std::map<Vec6, int> pt_index;
    for (size_t i = 0; i < pts.size(); ++i) { Vec6 v; for (int k = 0; k < 6; ++k) v[k] = FP3::k(pts[i][k]); pt_index[v] = static_cast<int>(i); }
    // distinct lines by the RREF of their 2x6 basis
    std::map<std::array<Vec6, 2>, std::pair<Vec6, Vec6>> lines;
    auto line_key = [](Vec6 a, Vec6 b) {
        std::array<Vec6, 2> M = {a, b};
        int rk = 0;
        for (int c = 0; c < 6 && rk < 2; ++c) {
            int piv = -1;
            for (int r = rk; r < 2; ++r) if (!M[r][c].is_zero()) { piv = r; break; }
            if (piv < 0) continue;
            std::swap(M[rk], M[piv]);
            FP3 iv = inv(M[rk][c]);
            for (int j = c; j < 6; ++j) M[rk][j] = mul(M[rk][j], iv);
            for (int r = 0; r < 2; ++r) if (r != rk && !M[r][c].is_zero()) { FP3 f = M[r][c]; for (int j = c; j < 6; ++j) M[r][j] = sub(M[r][j], mul(f, M[rk][j])); }
            ++rk;
        }
        return M;
    };
    size_t n_dir = 0;
    for (size_t i = 0; i < pts.size(); ++i) {
        Vec6 v; for (int k = 0; k < 6; ++k) v[k] = FP3::k(pts[i][k]);
        for (const auto& w : dirs_at[i]) { lines[line_key(v, w)] = {v, w}; ++n_dir; }
    }
    std::cout << "[stage2A] F_13-points=" << pts.size() << " F_13-lines=" << lines.size() << " (" << secs() << "s)\n";
    // 2B: F_13-surfaces through each F_13-line.
    std::vector<std::pair<Vec6, Vec6>> line_list;
    for (const auto& [k, ab] : lines) line_list.push_back(ab);
    std::vector<std::vector<QuadSurf>> found(line_list.size());
    parallel_for(line_list.size(), threads, [&](size_t li) {
        const auto& [A, w] = line_list[li];
        std::vector<LineRec> ms;
        for (int t = 0; t < 14; ++t) {
            Vec6 p;
            if (t == 13) p = w; else for (int k = 0; k < 6; ++k) p[k] = add(A[k], scale(w[k], t));
            p = normalize6(p);
            auto it = pt_index.find(p);
            if (it == pt_index.end()) continue;
            for (const auto& d : dirs_at[it->second]) {
                std::vector<Vec6> rows = {A, w, d};
                if (span_rank(rows) < 3) continue;   // the line l itself
                ms.push_back({p, d});
            }
        }
        std::set<SurfKey> seen;
        surfaces_through_line(F, A, w, ms, found[li], seen);
    });
    std::map<SurfKey, QuadSurf> surf;
    for (auto& v : found) for (auto& S : v) surf.emplace(surf_key(S), S);
    size_t after2a = surf.size();
    std::cout << "[stage2B] F_13-surfaces=" << after2a << " (" << secs() << "s)\n";
    // 2C: surfaces sharing a non-rational ruling with an F_13-surface (Galois orbits of size 3).
    std::vector<int> reps_fp;
    for (int id = 0; id < 2197; ++id) { FP3 x = FP3::from_id(id); if (x.is_f13()) continue; if (id < frob(x, 1).id() && id < frob(x, 2).id()) reps_fp.push_back(id); }
    std::vector<QuadSurf> rat;
    for (const auto& [k, S] : surf) if (S.orbit_size == 1) rat.push_back(S);
    struct Job { int s, fam, pid; };
    std::vector<Job> jobs;
    for (size_t si = 0; si < rat.size(); ++si) for (int fam = 0; fam < 2; ++fam) for (int pid : reps_fp) jobs.push_back({static_cast<int>(si), fam, pid});
    std::vector<std::vector<QuadSurf>> found3(jobs.size());
    parallel_for(jobs.size(), threads, [&](size_t ji) {
        const auto& jb = jobs[ji];
        const QuadSurf& S = rat[jb.s];
        Vec6 P0, P1;
        ruling_line3(S, jb.fam, jb.pid, P0, P1);
        std::vector<LineRec> ms;
        std::mt19937 rr(static_cast<uint32_t>(ji * 2654435761u + 7));
        for (int t = 0; t < 12; ++t) {
            FP3 lam = FP3::from_id(1 + static_cast<int>(rr() % 2196));
            std::array<FP3, 6> p;
            for (int k = 0; k < 6; ++k) p[k] = add(P0[k], mul(lam, P1[k]));
            std::vector<std::array<FP3, 6>> dirs;
            seedport::find_lines_at_point_fp3(fterms, p, dirs, nullptr);
            for (const auto& d : dirs) {
                std::vector<Vec6> rows = {P0, P1, d};
                if (span_rank(rows) < 3) continue;
                Vec6 x; for (int k = 0; k < 6; ++k) x[k] = add(p[k], d[k]);
                if (pt_on_surf(S, x)) continue;   // the other ruling of S through p
                ms.push_back({p, d});
            }
        }
        if (ms.size() < 3) return;
        std::set<SurfKey> seen;
        surfaces_through_line(F, P0, P1, ms, found3[ji], seen);
    });
    for (auto& v : found3) for (auto& S : v) {
        surf.emplace(surf_key(S), S);
        for (int k = 1; k < 3; ++k) { QuadSurf Sk = frob_surf(S, k); surf.emplace(surf_key(Sk), Sk); }
    }
    // group into Galois orbits
    std::vector<QuadSurf> reps;
    {
        std::set<SurfKey> seen;
        for (const auto& [k, S] : surf) {
            if (seen.count(k)) continue;
            reps.push_back(S);
            for (int j = 0; j < 3; ++j) seen.insert(surf_key(frob_surf(S, j)));
        }
    }
    int rounds = 1;
    int n13 = 0, n3 = 0;
    for (const auto& S : reps) (S.orbit_size == 1 ? n13 : n3)++;
    std::cout << "[stage2C] geometric surfaces=" << surf.size() << " orbits=" << reps.size() << " (F_13: " << n13 << ", F_13^3: " << n3 << ") (" << secs() << "s)\n";
    size_t all_size = surf.size();
    // ---- stage 3 --------------------------------------------------------------------------------
    int M = static_cast<int>(reps.size());
    std::vector<int> div_ok(M, 0), mf4(M, 0), mf12(M, 0);
    std::vector<std::vector<int>> Pm(M, std::vector<int>(6188, 0));
    std::vector<std::string> keys0(M), keys1(M), keys2(M);
    parallel_for(static_cast<size_t>(M), threads, [&](size_t o) {
        QuadSurf S = reps[o];
        SurfDecomp D = decompose(F, S);
        div_ok[o] = D.ok;
        if (!D.ok) return;
        mf4[o] = verify_koszul4(F, D);
        mf12[o] = S.orbit_size == 3 ? verify_weil12(F, D) : 1;
        HPoly J = jacobian_det(D);
        for (int i = 0; i < 6188; ++i) Pm[o][i] = S.orbit_size == 1 ? J.c[i].c0 : md(3 * J.c[i].c0);
        keys0[o] = key_string(surf_key(S));
        QuadSurf S1 = S, S2 = S;
        for (int r = 0; r < 2; ++r) for (int c = 0; c < 6; ++c) { S1.L[r][c] = frob(S.L[r][c], 1); S2.L[r][c] = frob(S.L[r][c], 2); }
        for (int j = 0; j < 21; ++j) { S1.q2[j] = frob(S.q2[j], 1); S2.q2[j] = frob(S.q2[j], 2); }
        // L of a conjugate is still in RREF (Frobenius fixes 0 and 1), q reduction commutes with Frobenius.
        keys1[o] = key_string(surf_key(S1));
        keys2[o] = key_string(surf_key(S2));
    });
    bool all_div = true, all_mf = true;
    for (int o = 0; o < M; ++o) { all_div &= div_ok[o] != 0; all_mf &= (mf4[o] && mf12[o]); }
    std::vector<int> w(M, 0);
    int colrank = -1, residual = -1;
    bool consistent = false;
    if (smooth && M > 0) {
        int R = JR.r_dim[12];
        std::vector<std::vector<int>> aug(R, std::vector<int>(M + 1, 0));
        std::vector<std::vector<uint8_t>> cols(M);
        for (int o = 0; o < M; ++o) cols[o] = JR.project(Pm[o], 12);
        for (int r = 0; r < R; ++r) { for (int o = 0; o < M; ++o) aug[r][o] = cols[o][r]; aug[r][M] = vP[r]; }
        int rk = 0;
        std::vector<int> pc;
        for (int c = 0; c < M; ++c) {
            int piv = -1;
            for (int r = rk; r < R; ++r) if (aug[r][c]) { piv = r; break; }
            if (piv < 0) continue;
            std::swap(aug[rk], aug[piv]);
            int iv = INV13[aug[rk][c]];
            for (int j = 0; j <= M; ++j) aug[rk][j] = md(aug[rk][j] * iv);
            for (int r = 0; r < R; ++r) if (r != rk && aug[r][c]) { int f = aug[r][c]; for (int j = 0; j <= M; ++j) aug[r][j] = md(aug[r][j] - f * aug[rk][j]); }
            pc.push_back(c); ++rk;
        }
        colrank = rk;
        consistent = true;
        for (int r = rk; r < R; ++r) if (aug[r][M]) consistent = false;
        if (consistent && rk == M) for (int r = 0; r < M; ++r) w[pc[r]] = aug[r][M];
        residual = 0;
        for (int r = 0; r < R; ++r) {
            int acc = 0;
            for (int o = 0; o < M; ++o) acc += w[o] * cols[o][r];
            if (md(acc) != vP[r]) ++residual;
        }
    }
    bool exact = consistent && colrank == M && residual == 0;
    std::ofstream fo(argv[2]);
    fo << "{\n  \"smooth_R25_zero\": " << (smooth ? "true" : "false") << ",\n  \"catalecticant_ranks\": [" << cat[0] << "," << cat[1] << "," << cat[2] << "],\n"
       << "  \"lie_aut_dim\": " << lie << ",\n  \"P_target_mult_ranks_d0_to_d6\": [";
    for (int d = 0; d <= 6; ++d) fo << mult[d] << (d < 6 ? "," : "");
    fo << "],\n  \"F13_points_on_X\": " << pts.size() << ",\n  \"F13_lines_on_X\": " << lines.size() << ",\n  \"F13_surfaces\": " << after2a << ",\n  \"propagation_rounds\": " << rounds
       << ",\n  \"geometric_surfaces\": " << all_size << ",\n  \"orbits\": " << M << ",\n  \"f13_orbits\": " << n13 << ",\n  \"fp3_orbits\": " << n3
       << ",\n  \"all_divisions_exact\": " << (all_div ? "true" : "false") << ",\n  \"all_mfs_verified\": " << (all_mf ? "true" : "false")
       << ",\n  \"R12_column_rank\": " << colrank << ",\n  \"R12_residual_nonzeros\": " << residual << ",\n  \"exact_weight_recovery\": " << (exact ? "true" : "false")
       << ",\n  \"seconds\": " << secs() << ",\n  \"recovered\": [\n";
    for (int o = 0; o < M; ++o)
        fo << "    {\"size\": " << reps[o].orbit_size << ", \"weight\": " << w[o] << ", \"mf4\": " << mf4[o] << ", \"mf12\": " << mf12[o]
           << ", \"keys\": [\"" << keys0[o] << "\",\"" << keys1[o] << "\",\"" << keys2[o] << "\"]}" << (o + 1 < M ? ",\n" : "\n");
    fo << "  ]\n}\n";
    std::cout << "{\"smooth\":" << (smooth ? "true" : "false") << ",\"orbits\":" << M << ",\"f13\":" << n13 << ",\"fp3\":" << n3 << ",\"mfs\":" << (all_mf ? "true" : "false")
              << ",\"colrank\":" << colrank << ",\"residual\":" << residual << ",\"exact\":" << (exact ? "true" : "false") << ",\"seconds\":" << secs() << "}\n";
    return exact ? 0 : 1;
}

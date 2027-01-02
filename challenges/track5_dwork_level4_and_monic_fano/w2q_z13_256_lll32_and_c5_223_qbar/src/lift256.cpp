// lift256.cpp
// Wave 2q, Task 1.2: push the joint lift of the fourteen surfaces together with the sextic from
// Z / 13^64 (Wave 2p) to Z / 13^256 and read off the gauge-free cross ratios at that precision.
//
// The system is the Wave 2p joint system: 797 unknowns (the 14 x 24 entries of the surface matrices
// and the 461 free coefficients of the sextic, the coefficient of x_0^6 normalised to 1) and 686
// equations (the 49 coefficients of F restricted to each surface). Its differential at the witness
// has rank 664 and kernel 133, exactly the gauge, and the same 133 coordinates are frozen.
//
// What is new is the lifting schedule. Wave 2p used linear Hensel with the pivot block inverted
// modulo 13, one digit per step. Here the lift runs in base B = 13^8:
//   phase A  seven one-digit steps with the mod-13 inverse bring the point to Z / 13^8;
//   phase B  the 664 x 664 pivot block of the differential at that point is inverted modulo 13^8;
//   phase C  for j = 1 .. K/8 - 1 the residual, computed with only j + 1 limbs (that is modulo
//            13^(8(j+1)), which is exact because reduction is truncation), vanishes modulo 13^(8j);
//            its limb j is multiplied by the mod-13^8 inverse and the correction is written into
//            limb j of the pivot unknowns.
// Phase C is correct because after phase A the differential is fixed modulo 13^8 (later corrections
// are multiples of 13^8), and the quadratic remainder of a correction of size 13^(8j) has valuation
// at least 16j >= 8j + 8. So each step gains eight digits, and the cost of step j grows like
// (j + 1)^2 instead of the full precision (K/8)^2 every time.
//
// The cross ratios are built exactly as in Wave 2p: four marked points of one P^1 factor of one
// surface, a marked point being a shared ruling line or the image of an intersection point.
#include "f13.hpp"
#include "jsonmin.hpp"
#include "surf.hpp"

#include <chrono>
#include <iostream>
#include <map>

using zp::Z;
using p6::Poly;
using p6::BiForm;

static std::chrono::steady_clock::time_point T0;
static double secs() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - T0).count(); }

static std::string z_limbs_json(const Z& x) {
    std::ostringstream o;
    o << "[";
    for (int i = 0; i < zp::g_nl; ++i) { if (i) o << ","; o << x.a[i]; }
    o << "]";
    return o.str();
}

// Restrictions of every degree d monomial to the surface.
struct AllRestr {
    std::vector<BiForm> r;
};
struct ARCtx { int d; std::vector<BiForm>* out; std::vector<BiForm> xc; };
static void ar_rec(ARCtx& ctx, int var, int rem, p6::Mon& cur, const BiForm& acc) {
    if (var == 5) {
        cur[5] = rem;
        BiForm a = acc;
        for (int e = 0; e < rem; ++e) a = p6::bmul(a, ctx.xc[5]);
        (*ctx.out)[p6::mon_index(cur)] = a;
        return;
    }
    BiForm a = acc;
    for (int e = 0; e <= rem; ++e) {
        cur[var] = e;
        ar_rec(ctx, var + 1, rem - e, cur, a);
        if (e < rem) a = p6::bmul(a, ctx.xc[var]);
    }
}
static std::vector<BiForm> restrict_all_monomials(const Z V[4][6], int d) {
    std::vector<BiForm> out(p6::nm(d), BiForm(d, d));
    ARCtx ctx;
    ctx.d = d;
    ctx.out = &out;
    ctx.xc.resize(6);
    for (int c = 0; c < 6; ++c) ctx.xc[c] = p6::coord_biform(V, c);
    BiForm one(0, 0); one.at(0, 0) = zp::from_i64(1);
    p6::Mon cur{};
    ar_rec(ctx, 0, d, cur, one);
    return out;
}

static const int NS = 14, NV = NS * 24, NF = 461, NX = NV + NF, NE = NS * 49;

struct State {
    Z V[NS][4][6];
    Poly F;
    State() : F(6) {}
};

static void residual(const State& s, std::vector<Z>& r) {
    r.assign(NE, Z());
    for (int i = 0; i < NS; ++i) {
        BiForm b = p6::restrict_to_surface(s.F, s.V[i]);
        for (int k = 0; k < 49; ++k) r[i * 49 + k] = b.c[k];
    }
}

// The Jacobian modulo 13 at the current state.
static void jacobian13(const State& s, std::vector<std::vector<int>>& J) {
    J.assign(NE, std::vector<int>(NX, 0));
    for (int i = 0; i < NS; ++i) {
        for (int c = 0; c < 6; ++c) {
            Poly dF = p6::pderiv(s.F, c);
            BiForm b = p6::restrict_to_surface(dF, s.V[i]);
            for (int a = 0; a <= 5; ++a) for (int bb = 0; bb <= 5; ++bb) {
                int val = zp::mod13(b.at(a, bb));
                if (!val) continue;
                int di[4] = {a, a, a + 1, a + 1};
                int dj[4] = {bb, bb + 1, bb, bb + 1};
                for (int rr = 0; rr < 4; ++rr) {
                    int row = i * 49 + di[rr] * 7 + dj[rr];
                    int col = i * 24 + rr * 6 + c;
                    J[row][col] = f13::md(J[row][col] + val);
                }
            }
        }
        auto mr = restrict_all_monomials(s.V[i], 6);
        for (int m = 1; m < 462; ++m) for (int k = 0; k < 49; ++k) {
            int val = zp::mod13(mr[m].c[k]);
            if (val) J[i * 49 + k][NV + m - 1] = val;
        }
    }
}

int main(int argc, char** argv) {
    T0 = std::chrono::steady_clock::now();
    std::string witness, outj, dumpj, compare;
    int K = 256, fault = 0;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto nx = [&]() { return std::string(argv[++i]); };
        if (a == "--witness") witness = nx();
        else if (a == "--K") K = std::stoi(nx());
        else if (a == "--out") outj = nx();
        else if (a == "--dump") dumpj = nx();
        else if (a == "--compare") compare = nx();
        else if (a == "--fault") fault = std::stoi(nx());
        else { std::cerr << "unknown option " << a << "\n"; return 2; }
    }
    zp::set_K(K);
    std::ostringstream js;
    js << "{\n  \"K\": " << K << ", \"modulus\": \"13^" << K << "\",\n";

    std::string ws = jm::slurp(witness);
    auto Fw = jm::get_uints(ws, "F_coeffs");
    auto Vw = jm::get_uints(ws, "orbits_V");
    if (Fw.size() != 462 || Vw.size() != static_cast<size_t>(NS) * 4 * 6 * 3) {
        std::cerr << "unexpected witness shapes " << Fw.size() << " " << Vw.size() << "\n"; return 2;
    }
    State s;
    for (int i = 0; i < 462; ++i) s.F.c[i] = zp::from_i64(static_cast<long long>(Fw[i] % 13));
    for (int i = 0; i < NS; ++i) for (int r = 0; r < 4; ++r) for (int c = 0; c < 6; ++c)
        s.V[i][r][c] = zp::from_i64(static_cast<long long>(Vw[((i * 4 + r) * 6 + c) * 3] % 13));
    // planted fault: move one coefficient of the sextic off the witness modulo 13
    if (fault == 1) { s.F.c[5] = zp::add(s.F.c[5], zp::from_i64(1)); js << "  \"planted_fault\": \"F[5] += 1 mod 13\",\n"; }
    std::vector<Z> r0;
    residual(s, r0);
    int start_nonzero = 0;
    for (int k = 0; k < NE; ++k) if (!zp::is_zero(r0[k])) ++start_nonzero;
    js << "  \"witness_residual_nonzero_mod13\": " << start_nonzero << ",\n";
    { int bad = 0; for (int k = 0; k < NE; ++k) if (zp::mod13(r0[k])) ++bad; js << "  \"witness_residual_nonzero_reduced\": " << bad << ",\n"; }

    // differential and gauge slice
    std::vector<std::vector<int>> J;
    jacobian13(s, J);
    std::vector<int> pivcol, pivrow;
    {
        std::vector<std::vector<int>> A = J;
        std::vector<int> rowid(NE);
        for (int i = 0; i < NE; ++i) rowid[i] = i;
        int r = 0;
        for (int c = 0; c < NX && r < NE; ++c) {
            int p = -1;
            for (int i = r; i < NE; ++i) if (f13::md(A[i][c])) { p = i; break; }
            if (p < 0) continue;
            std::swap(A[r], A[p]);
            std::swap(rowid[r], rowid[p]);
            int iv = f13::INV[f13::md(A[r][c])];
            for (int j = 0; j < NX; ++j) A[r][j] = f13::md(A[r][j] * iv);
            for (int i = 0; i < NE; ++i) if (i != r && f13::md(A[i][c])) {
                int f = f13::md(A[i][c]);
                for (int j = 0; j < NX; ++j) A[i][j] = f13::md(A[i][j] - f * A[r][j]);
            }
            pivcol.push_back(c);
            pivrow.push_back(rowid[r]);
            ++r;
        }
    }
    int rank = static_cast<int>(pivcol.size());
    js << "  \"jacobian\": {\"rows\": " << NE << ", \"cols\": " << NX << ", \"rank_mod13\": " << rank
       << ", \"kernel\": " << NX - rank << ", \"expected_gauge\": " << 14 * 7 + 35 << ", \"row_defect\": " << NE - rank << "},\n";
    std::cout << "[jac] rank=" << rank << " kernel=" << NX - rank << " (" << secs() << "s)\n";

    // ---- phase A: one digit per step up to 13^8, using the inverse of the pivot block modulo 13 ----
    std::vector<std::vector<int>> Inv(rank, std::vector<int>(rank, 0));
    {
        std::vector<std::vector<int>> A(rank, std::vector<int>(2 * rank, 0));
        for (int i = 0; i < rank; ++i) { for (int j = 0; j < rank; ++j) A[i][j] = f13::md(J[pivrow[i]][pivcol[j]]); A[i][rank + i] = 1; }
        for (int c = 0; c < rank; ++c) {
            int p = -1;
            for (int i = c; i < rank; ++i) if (f13::md(A[i][c])) { p = i; break; }
            if (p < 0) { std::cerr << "pivot block singular\n"; return 3; }
            std::swap(A[c], A[p]);
            int iv = f13::INV[f13::md(A[c][c])];
            for (int j = 0; j < 2 * rank; ++j) A[c][j] = f13::md(A[c][j] * iv);
            for (int i = 0; i < rank; ++i) if (i != c && f13::md(A[i][c])) {
                int f = f13::md(A[i][c]);
                for (int j = 0; j < 2 * rank; ++j) A[i][j] = f13::md(A[i][j] - f * A[c][j]);
            }
        }
        for (int i = 0; i < rank; ++i) for (int j = 0; j < rank; ++j) Inv[i][j] = A[i][rank + j];
    }
    std::cout << "[inv13] pivot block inverted modulo 13 (" << secs() << "s)\n";
    const int KFULL = K;
    auto set_prec = [&](int nl) { zp::g_nl = nl; zp::g_K = 8 * nl; };
    std::vector<int> digit_val;
    std::vector<std::string> phase_log;
    bool lift_ok = true;
    set_prec(1);
    for (int step = 1; step <= 7 && lift_ok; ++step) {
        std::vector<Z> r;
        residual(s, r);
        int minv = 8;
        for (int k = 0; k < NE; ++k) minv = std::min(minv, zp::val13(r[k]));
        digit_val.push_back(minv);
        if (minv >= 8) break;
        if (minv < step) { lift_ok = false; break; }
        std::vector<int> rhs(rank);
        for (int i = 0; i < rank; ++i) {
            Z t = r[pivrow[i]];
            for (int e = 0; e < minv; ++e) t = zp::div13(t);
            rhs[i] = f13::md(-zp::mod13(t));
        }
        Z scale = zp::pow13(minv);
        for (int i = 0; i < rank; ++i) {
            int acc = 0;
            for (int j = 0; j < rank; ++j) if (Inv[i][j] && rhs[j]) acc += Inv[i][j] * rhs[j];
            int d = f13::md(acc);
            if (!d) continue;
            Z delta = zp::mul(zp::from_i64(d), scale);
            int col = pivcol[i];
            if (col < NV) { int si = col / 24, rr = (col % 24) / 6, cc = col % 6; s.V[si][rr][cc] = zp::add(s.V[si][rr][cc], delta); }
            else { int m = col - NV + 1; s.F.c[m] = zp::add(s.F.c[m], delta); }
        }
    }
    {
        std::vector<Z> r;
        residual(s, r);
        int nz = 0;
        for (int k = 0; k < NE; ++k) if (!zp::is_zero(r[k])) ++nz;
        phase_log.push_back("phaseA_residual_nonzero_mod_13^8=" + std::to_string(nz));
        if (nz) lift_ok = false;
    }
    std::cout << "[phaseA] point known modulo 13^8, ok=" << lift_ok << " (" << secs() << "s)\n";

    // ---- phase B: the differential modulo 13^8 at this point, pivot block inverted modulo 13^8 ----
    std::vector<std::vector<zp::u64>> Inv8(rank, std::vector<zp::u64>(rank, 0));
    const zp::u64 LB = zp::LB;
    {
        // exact differential modulo 13^8 (same index pattern as jacobian13)
        std::vector<std::vector<zp::u64>> J8(NE, std::vector<zp::u64>(NX, 0));
        for (int i = 0; i < NS; ++i) {
            for (int c = 0; c < 6; ++c) {
                Poly dF = p6::pderiv(s.F, c);
                BiForm bf = p6::restrict_to_surface(dF, s.V[i]);
                for (int a2 = 0; a2 <= 5; ++a2) for (int bb = 0; bb <= 5; ++bb) {
                    zp::u64 val = bf.at(a2, bb).a[0];
                    if (!val) continue;
                    int di[4] = {a2, a2, a2 + 1, a2 + 1};
                    int dj[4] = {bb, bb + 1, bb, bb + 1};
                    for (int rr = 0; rr < 4; ++rr) {
                        int row = i * 49 + di[rr] * 7 + dj[rr];
                        int col = i * 24 + rr * 6 + c;
                        J8[row][col] = (J8[row][col] + val) % LB;
                    }
                }
            }
            auto mr = restrict_all_monomials(s.V[i], 6);
            for (int m = 1; m < 462; ++m) for (int k = 0; k < 49; ++k) {
                zp::u64 val = mr[m].c[k].a[0];
                if (val) J8[i * 49 + k][NV + m - 1] = val;
            }
        }
        // consistency with the mod-13 differential used to choose the slice
        int mism = 0;
        for (int i = 0; i < NE; ++i) for (int j = 0; j < NX; ++j) if (static_cast<int>(J8[i][j] % 13) != f13::md(J[i][j])) ++mism;
        phase_log.push_back("phaseB_differential_mod13_mismatches=" + std::to_string(mism));
        if (mism) lift_ok = false;
        auto inv8 = [&](zp::u64 x) { Z z; z.a[0] = x; return zp::inv(z).a[0]; };   // g_nl = 1 here
        std::vector<std::vector<zp::u64>> A(rank, std::vector<zp::u64>(2 * rank, 0));
        for (int i = 0; i < rank; ++i) { for (int j = 0; j < rank; ++j) A[i][j] = J8[pivrow[i]][pivcol[j]]; A[i][rank + i] = 1; }
        for (int c = 0; c < rank; ++c) {
            int p = -1;
            for (int i = c; i < rank; ++i) if (A[i][c] % 13) { p = i; break; }
            if (p < 0) { std::cerr << "pivot block singular modulo 13^8\n"; return 3; }
            std::swap(A[c], A[p]);
            zp::u64 iv = inv8(A[c][c]);
            for (int j = 0; j < 2 * rank; ++j) A[c][j] = (A[c][j] * iv) % LB;
            for (int i = 0; i < rank; ++i) if (i != c && A[i][c]) {
                zp::u64 f = LB - A[i][c];
                for (int j = 0; j < 2 * rank; ++j) if (A[c][j]) A[i][j] = (A[i][j] + f * A[c][j]) % LB;
            }
        }
        for (int i = 0; i < rank; ++i) for (int j = 0; j < rank; ++j) Inv8[i][j] = A[i][rank + j];
        // check: Inv8 * block = identity modulo 13^8
        int bad = 0;
        for (int i = 0; i < rank && bad < 5; ++i) for (int j = 0; j < rank; ++j) {
            zp::u64 acc = 0;
            for (int t = 0; t < rank; ++t) if (Inv8[i][t]) acc = (acc + Inv8[i][t] * J8[pivrow[t]][pivcol[j]]) % LB;
            if (acc != (i == j ? 1u : 0u)) ++bad;
        }
        phase_log.push_back("phaseB_inverse_identity_failures=" + std::to_string(bad));
        if (bad) lift_ok = false;
    }
    std::cout << "[phaseB] pivot block inverted modulo 13^8 (" << secs() << "s)\n";

    // ---- phase C: eight digits per step ----
    std::vector<double> step_secs;
    for (int j = 1; j < KFULL / 8 && lift_ok; ++j) {
        set_prec(j + 1);
        std::vector<Z> r;
        residual(s, r);
        // every equation must vanish modulo 13^(8j): limbs below j are zero
        for (int k = 0; k < NE && lift_ok; ++k) for (int t = 0; t < j; ++t) if (r[k].a[t]) { lift_ok = false; break; }
        if (!lift_ok) { phase_log.push_back("phaseC_precondition_failed_at_j=" + std::to_string(j)); break; }
        std::vector<zp::u64> rhs(rank);
        for (int i = 0; i < rank; ++i) rhs[i] = (LB - r[pivrow[i]].a[j]) % LB;
        for (int i = 0; i < rank; ++i) {
            zp::u64 acc = 0;
            for (int t = 0; t < rank; ++t) if (Inv8[i][t] && rhs[t]) acc = (acc + Inv8[i][t] * rhs[t]) % LB;
            if (!acc) continue;
            Z delta;                      // acc * 13^(8j): a single limb at position j
            delta.a[j] = acc;
            int col = pivcol[i];
            if (col < NV) { int si = col / 24, rr = (col % 24) / 6, cc = col % 6; s.V[si][rr][cc] = zp::add(s.V[si][rr][cc], delta); }
            else { int m = col - NV + 1; s.F.c[m] = zp::add(s.F.c[m], delta); }
        }
        digit_val.push_back(8 * (j + 1));
        step_secs.push_back(secs());
    }
    set_prec(KFULL / 8);
    js << "  \"schedule\": {\"phaseA_one_digit_steps\": 7, \"phaseC_eight_digit_steps\": " << (KFULL / 8 - 1)
       << ", \"log\": [";
    for (size_t i = 0; i < phase_log.size(); ++i) { if (i) js << ", "; js << "\"" << phase_log[i] << "\""; }
    js << "]},\n";
    {
        std::vector<Z> r;
        residual(s, r);
        int nz = 0;
        for (int k = 0; k < NE; ++k) if (!zp::is_zero(r[k])) ++nz;
        lift_ok = lift_ok && (nz == 0);
        js << "  \"lift\": {\"steps\": " << digit_val.size() << ", \"final_nonzero_equations\": " << nz
           << ", \"ok\": " << (lift_ok ? "true" : "false") << "},\n";
        std::cout << "[lift] nonzero=" << nz << " ok=" << lift_ok << " (" << secs() << "s)\n";
    }
    // the reduction modulo 13 must still be the witness
    {
        bool red = true;
        for (int i = 0; i < 462 && red; ++i) if (zp::mod13(s.F.c[i]) != static_cast<int>(Fw[i] % 13)) red = false;
        js << "  \"reduces_to_witness\": " << (red ? "true" : "false") << ",\n";
    }
    // agreement with an independent lower-precision lift in the same gauge slice
    if (!compare.empty()) {
        std::string cs = jm::slurp(compare);
        long long Kc = jm::get_int(cs, "K");
        int nlc = static_cast<int>(Kc / 8);
        auto Fc = jm::get_uints(cs, "F");
        auto Vc = jm::get_uints(cs, "V");
        bool shape = (Fc.size() == static_cast<size_t>(462 * nlc)) && (Vc.size() == static_cast<size_t>(NS * 24 * nlc));
        int fmis = 0, vmis = 0;
        if (shape) {
            for (int i = 0; i < 462; ++i) for (int t = 0; t < nlc; ++t) if (s.F.c[i].a[t] != Fc[i * nlc + t]) { ++fmis; break; }
            for (int i = 0; i < NS; ++i) for (int r = 0; r < 4; ++r) for (int c = 0; c < 6; ++c) {
                int idx = (i * 4 + r) * 6 + c;
                for (int t = 0; t < nlc; ++t) if (s.V[i][r][c].a[t] != Vc[idx * nlc + t]) { ++vmis; break; }
            }
        }
        js << "  \"compare\": {\"K\": " << Kc << ", \"shape_ok\": " << (shape ? "true" : "false")
           << ", \"F_mismatches\": " << fmis << ", \"V_mismatches\": " << vmis
           << ", \"agree\": " << ((shape && !fmis && !vmis) ? "true" : "false") << "},\n";
    }

    // ---- marked points and cross ratios -------------------------------------------------------
    std::vector<sf::Surface> S(NS);
    for (int i = 0; i < NS; ++i) S[i] = sf::make_surface(s.V[i]);
    int pres_ok = 0;
    for (int i = 0; i < NS; ++i) if (S[i].ok) ++pres_ok;
    js << "  \"presentations_ok\": " << pres_ok << ",\n";

    // a ruling line of family f at parameter (a:b); family 0 fixes (s:t), family 1 fixes (u:v)
    auto ruling_vectors = [&](int i, int fam, const Z& a, const Z& b, Z out0[6], Z out1[6]) {
        for (int c = 0; c < 6; ++c) {
            if (fam == 0) {
                out0[c] = zp::add(zp::mul(a, s.V[i][0][c]), zp::mul(b, s.V[i][2][c]));
                out1[c] = zp::add(zp::mul(a, s.V[i][1][c]), zp::mul(b, s.V[i][3][c]));
            } else {
                out0[c] = zp::add(zp::mul(a, s.V[i][0][c]), zp::mul(b, s.V[i][1][c]));
                out1[c] = zp::add(zp::mul(a, s.V[i][2][c]), zp::mul(b, s.V[i][3][c]));
            }
        }
    };
    // marked[i][fam] = list of (a,b) on that P^1 factor, with a tag for provenance
    struct Marked { Z a, b; int kind; int other; };
    std::vector<std::array<std::vector<Marked>, 2>> marked(NS);
    int shared_lines = 0;
    for (int i = 0; i < NS; ++i) for (int j = 0; j < NS; ++j) {
        if (i == j || !S[i].ok || !S[j].ok) continue;
        for (int fam = 0; fam < 2; ++fam) {
            // the four conditions L_{j,k}(ruling vectors) = 0 are linear in (a, b)
            std::vector<std::vector<Z>> M(4, std::vector<Z>(2));
            for (int k = 0; k < 2; ++k) {
                Z c0[6], c1[6];
                // coefficient of a
                Z one = zp::from_i64(1), zero;
                ruling_vectors(i, fam, one, zero, c0, c1);
                Z la0, la1;
                for (int c = 0; c < 6; ++c) { la0 = zp::add(la0, zp::mul(S[j].L[k].c[c], c0[c])); la1 = zp::add(la1, zp::mul(S[j].L[k].c[c], c1[c])); }
                ruling_vectors(i, fam, zero, one, c0, c1);
                Z lb0, lb1;
                for (int c = 0; c < 6; ++c) { lb0 = zp::add(lb0, zp::mul(S[j].L[k].c[c], c0[c])); lb1 = zp::add(lb1, zp::mul(S[j].L[k].c[c], c1[c])); }
                M[2 * k][0] = la0; M[2 * k][1] = lb0;
                M[2 * k + 1][0] = la1; M[2 * k + 1][1] = lb1;
            }
            std::vector<std::vector<Z>> MM = M;
            zp::Echelon E = zp::rref(MM, 2);
            if (E.rank != 1) continue;          // rank 0 means the whole family lies in Lambda_j, rank 2 means none
            // kernel: a = -MM[0][freecol], b = 1 after normalising
            int freec = (E.col_piv[0] < 0) ? 0 : 1;
            Z a, b;
            if (freec == 1) { a = zp::neg(MM[0][1]); b = zp::from_i64(1); }
            else { a = zp::from_i64(1); b = zp::neg(MM[0][0]); }
            marked[i][fam].push_back({a, b, 0, j});
            ++shared_lines;
        }
    }
    js << "  \"shared_ruling_incidences\": " << shared_lines << ",\n";

    // intersection points: Lambda_i cap Lambda_j is a line, and the points are the common zeros of the
    // two quadrics restricted to it.
    int pts_found = 0;
    for (int i = 0; i < NS; ++i) for (int j = 0; j < NS; ++j) {
        if (i == j || !S[i].ok || !S[j].ok) continue;
        std::vector<std::vector<Z>> L(4, std::vector<Z>(6));
        for (int k = 0; k < 2; ++k) for (int c = 0; c < 6; ++c) { L[k][c] = S[i].L[k].c[c]; L[2 + k][c] = S[j].L[k].c[c]; }
        std::vector<std::vector<Z>> LL = L;
        zp::Echelon E = zp::rref(LL, 6);
        if (E.rank != 4) continue;
        std::vector<int> freecols;
        for (int c = 0; c < 6; ++c) if (E.col_piv[c] < 0) freecols.push_back(c);
        if (freecols.size() != 2) continue;
        Z base[2][6];
        for (int t = 0; t < 2; ++t) {
            for (int c = 0; c < 6; ++c) base[t][c] = Z();
            base[t][freecols[t]] = zp::from_i64(1);
            for (int rr = 0; rr < E.rank; ++rr) base[t][E.piv_col[rr]] = zp::neg(LL[rr][freecols[t]]);
        }
        // binary quadrics q_i, q_j on the line
        auto bq = [&](const Poly& q, Z out[3]) {
            for (int t = 0; t < 3; ++t) out[t] = Z();
            const auto& M2 = p6::mons()[2];
            for (size_t m = 0; m < M2.size(); ++m) {
                if (zp::is_zero(q.c[m])) continue;
                int v[2] = {-1, -1}, nv = 0;
                for (int c = 0; c < 6; ++c) for (int e = 0; e < M2[m][c]; ++e) v[nv++] = c;
                // (sum_t alpha_t base[t])_{v0} * (...)_{v1}
                for (int t1 = 0; t1 < 2; ++t1) for (int t2 = 0; t2 < 2; ++t2) {
                    Z term = zp::mul(q.c[m], zp::mul(base[t1][v[0]], base[t2][v[1]]));
                    out[t1 + t2] = zp::add(out[t1 + t2], term);
                }
            }
        };
        Z qi[3], qj[3];
        bq(S[i].q, qi);
        bq(S[j].q, qj);
        // every point of P^1(F_13) exactly once: (1 : t) for t in F_13, then (0 : 1)
        for (int pid = 0; pid < 14; ++pid) {
            int chart = (pid < 13) ? 0 : 1;
            {
                int t0 = (pid < 13) ? pid : 0;
                auto ev = [&](const Z c[3], const Z& tv) {
                    Z r;
                    if (chart == 0) { r = zp::add(zp::add(c[0], zp::mul(c[1], tv)), zp::mul(c[2], zp::mul(tv, tv))); }
                    else { r = zp::add(zp::add(c[2], zp::mul(c[1], tv)), zp::mul(c[0], zp::mul(tv, tv))); }
                    return r;
                };
                auto dv = [&](const Z c[3], const Z& tv) {
                    Z r;
                    if (chart == 0) r = zp::add(c[1], zp::mul(zp::from_i64(2), zp::mul(c[2], tv)));
                    else r = zp::add(c[1], zp::mul(zp::from_i64(2), zp::mul(c[0], tv)));
                    return r;
                };
                Z tv = zp::from_i64(t0);
                if (zp::mod13(ev(qi, tv)) || zp::mod13(ev(qj, tv))) continue;
                const Z* use = nullptr;
                if (zp::is_unit(dv(qi, tv))) use = qi; else if (zp::is_unit(dv(qj, tv))) use = qj; else continue;
                for (int it = 0; it < K + 4; ++it) {
                    Z f = ev(use, tv);
                    if (zp::is_zero(f)) break;
                    tv = zp::sub(tv, zp::mul(f, zp::inv(dv(use, tv))));
                }
                if (!zp::is_zero(ev(qi, tv)) || !zp::is_zero(ev(qj, tv))) continue;
                // the point in P^5
                Z pnt[6];
                for (int c = 0; c < 6; ++c) pnt[c] = (chart == 0) ? zp::add(base[0][c], zp::mul(tv, base[1][c]))
                                                                  : zp::add(zp::mul(tv, base[0][c]), base[1][c]);
                // solve sum_r z_r V_i[r] = pnt
                std::vector<std::vector<Z>> A(6, std::vector<Z>(5));
                for (int c = 0; c < 6; ++c) { for (int rr = 0; rr < 4; ++rr) A[c][rr] = s.V[i][rr][c]; A[c][4] = pnt[c]; }
                zp::Echelon E2 = zp::rref(A, 5, 4);
                if (E2.rank != 4) continue;
                bool cons = true;
                for (int rr = E2.rank; rr < 6; ++rr) if (!zp::is_zero(A[rr][4])) cons = false;
                if (!cons) continue;
                Z z[4];
                for (int rr = 0; rr < 4; ++rr) z[E2.piv_col[rr]] = A[rr][4];
                // (s:t) = (z0:z2) or (z1:z3); (u:v) = (z0:z1) or (z2:z3)
                if (zp::is_unit(z[0]) || zp::is_unit(z[2])) marked[i][0].push_back({z[0], z[2], 1, j});
                else marked[i][0].push_back({z[1], z[3], 1, j});
                if (zp::is_unit(z[0]) || zp::is_unit(z[1])) marked[i][1].push_back({z[0], z[1], 1, j});
                else marked[i][1].push_back({z[2], z[3], 1, j});
                ++pts_found;
            }
        }
    }
    js << "  \"intersection_point_incidences\": " << pts_found << ",\n";
    std::cout << "[marks] shared=" << shared_lines << " points=" << pts_found << " (" << secs() << "s)\n";

    // deduplicate marked points on each factor and build cross ratios
    auto cross = [&](const Marked& p1, const Marked& p2, const Marked& p3, const Marked& p4, Z& out) {
        auto det = [&](const Marked& x, const Marked& y) { return zp::sub(zp::mul(x.a, y.b), zp::mul(y.a, x.b)); };
        Z n1 = det(p1, p3), n2 = det(p2, p4), d1 = det(p1, p4), d2 = det(p2, p3);
        if (!zp::is_unit(d1) || !zp::is_unit(d2)) return false;
        out = zp::mul(zp::mul(n1, n2), zp::inv(zp::mul(d1, d2)));
        return true;
    };
    std::ostringstream kr;
    int nkappa = 0;
    for (int i = 0; i < NS && nkappa < 40; ++i) for (int fam = 0; fam < 2 && nkappa < 40; ++fam) {
        // dedupe by the mod 13 projective class
        std::vector<Marked> pts;
        std::vector<std::pair<int, int>> keys;
        for (const auto& m : marked[i][fam]) {
            int a = zp::mod13(m.a), b = zp::mod13(m.b);
            if (!a && !b) continue;
            int key;
            if (a) key = f13::md(b * f13::INV[a]);
            else key = 13;
            bool dup = false;
            for (auto& kk : keys) if (kk.first == key) dup = true;
            if (dup) continue;
            keys.push_back({key, 0});
            pts.push_back(m);
        }
        if (pts.size() < 4) continue;
        for (size_t a = 0; a + 3 < pts.size() && nkappa < 40; ++a) {
            Z k;
            if (!cross(pts[a], pts[a + 1], pts[a + 2], pts[a + 3], k)) continue;
            if (nkappa) kr << ",\n   ";
            kr << "{\"surface\": " << i << ", \"factor\": " << fam << ", \"marked\": " << pts.size()
               << ", \"kinds\": [" << pts[a].kind << "," << pts[a + 1].kind << "," << pts[a + 2].kind << "," << pts[a + 3].kind << "]"
               << ", \"kappa\": " << z_limbs_json(k) << "}";
            ++nkappa;
        }
    }
    js << "  \"cross_ratios\": [\n   " << kr.str() << "\n  ],\n  \"cross_ratio_count\": " << nkappa << ",\n";
    std::cout << "[kappa] count=" << nkappa << " (" << secs() << "s)\n";

    if (!dumpj.empty()) {
        std::ostringstream o;
        o << "{\n \"K\": " << K << ",\n \"F\": [";
        for (int i = 0; i < 462; ++i) { if (i) o << ","; o << z_limbs_json(s.F.c[i]); }
        o << "],\n \"V\": [";
        for (int i = 0; i < NS; ++i) for (int r = 0; r < 4; ++r) for (int c = 0; c < 6; ++c) { if (i || r || c) o << ","; o << z_limbs_json(s.V[i][r][c]); }
        o << "]\n}\n";
        std::ofstream f(dumpj);
        f << o.str();
    }
    js << "  \"seconds\": " << secs() << ",\n  \"all_checks_pass\": "
       << ((lift_ok && pres_ok == NS && nkappa > 0 && rank == NX - 133) ? "true" : "false") << "\n}\n";
    std::cout << js.str();
    if (!outj.empty()) { std::ofstream f(outj); f << js.str(); }
    return 0;
}

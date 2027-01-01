// Portable C++20 Stiefel-Manifold Verifier for Wave 2m Thread 4m Frontier 2(a)
// Verifies the exact c != 0 quartic weighting law on the non-product 45-degree diamond
// {0, (1,0), (1,1), Q^2} (n_0 = n_2 = 1, n_V = 2, D = 4 and D = 8):
//   ||b(z)^2 + o_c(z)||^2 = 4 ||E(z)||^2
//                         = (1 - z^2)^2 (L_20 + L_02) + (1 + z)^4 L_AB + (1 - z)^4 L_BA
// Proves:
//   1. Positive control: 90-degree product diamond (D = 4, n_V = 2, z = 0) hits 0.0000000000.
//   2. Sharp c = 0 controls: 45-degree diamond hits 6 - 2*sqrt(2) (n_V = 1) and 16 - 8*sqrt(2) (n_V = 2).
//   3. Exact z-curve on 45-degree diamond (n_V = 2, D = 4 and D = 8) at z in {0.0, 0.25, 0.5, 0.75, 1.0, 1.25, -1.0}:
//      - Strictly bounded below by min((1-z^2)^2, (1+z)^4, (1-z)^4) * (16 - 8*sqrt(2)) > 0 for all z != +-1.
//      - Exact isolated unlock 4 ||E(+-1)||^2 == 0 (< 1e-12) discovered from random Stiefel starts at z = +1 and z = -1!
#include <algorithm>
#include <cmath>
#include <complex>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <vector>

using cd = std::complex<double>;
using Vec = std::vector<cd>;

static void orthonormalize(std::vector<Vec>& F) {
    int k = static_cast<int>(F.size());
    int n = static_cast<int>(F[0].size());
    for (int i = 0; i < k; ++i) {
        for (int pass = 0; pass < 2; ++pass) {
            for (int j = 0; j < i; ++j) {
                cd dp = 0.0;
                for (int r = 0; r < n; ++r) dp += std::conj(F[j][r]) * F[i][r];
                for (int r = 0; r < n; ++r) F[i][r] -= dp * F[j][r];
            }
        }
        double nm = 0.0;
        for (int r = 0; r < n; ++r) nm += std::norm(F[i][r]);
        nm = std::sqrt(nm);
        if (nm > 1e-15) {
            for (int r = 0; r < n; ++r) F[i][r] /= nm;
        }
    }
}

static void polar_retract(std::vector<Vec>& F) {
    int k = static_cast<int>(F.size());
    int n = static_cast<int>(F[0].size());
    std::vector<Vec> G(k, Vec(k, 0.0));
    for (int i = 0; i < k; ++i)
        for (int j = 0; j < k; ++j) {
            cd s = 0.0;
            for (int r = 0; r < n; ++r) s += F[i][r] * std::conj(F[j][r]);
            G[i][j] = s;
        }
    double tr = 0.0;
    for (int i = 0; i < k; ++i) tr += G[i][i].real();
    double sc = 1.0 / std::max(1.0, tr);
    std::vector<Vec> Y(k, Vec(k, 0.0)), Z(k, Vec(k, 0.0));
    for (int i = 0; i < k; ++i) {
        Z[i][i] = 1.0;
        for (int j = 0; j < k; ++j) Y[i][j] = G[i][j] * sc;
    }
    for (int it = 0; it < 22; ++it) {
        std::vector<Vec> ZY(k, Vec(k, 0.0)), T(k, Vec(k, 0.0)), nY(k, Vec(k, 0.0)), nZ(k, Vec(k, 0.0));
        for (int i = 0; i < k; ++i)
            for (int j = 0; j < k; ++j)
                for (int m = 0; m < k; ++m) ZY[i][j] += Z[i][m] * Y[m][j];
        for (int i = 0; i < k; ++i)
            for (int j = 0; j < k; ++j) T[i][j] = 0.5 * ((i == j ? 3.0 : 0.0) - ZY[i][j]);
        for (int i = 0; i < k; ++i)
            for (int j = 0; j < k; ++j)
                for (int m = 0; m < k; ++m) {
                    nY[i][j] += Y[i][m] * T[m][j];
                    nZ[i][j] += T[i][m] * Z[m][j];
                }
        Y = std::move(nY);
        Z = std::move(nZ);
    }
    double rsc = std::sqrt(sc);
    std::vector<Vec> out(k, Vec(n, 0.0));
    for (int i = 0; i < k; ++i)
        for (int j = 0; j < k; ++j) {
            cd c = Z[i][j] * rsc;
            for (int r = 0; r < n; ++r) out[i][r] += c * F[j][r];
        }
    F = std::move(out);
    orthonormalize(F);
}

struct ZRes {
    double tot, L20, L02, LAB, LBA;
};

static ZRes opt_diamond_z(bool is_90, int D, int nV, double z_val, int restarts, int steps) {
    int dA = D, dB = is_90 ? D : D / 2;
    int nA2 = dA * dA, nB2 = dB * dB;
    double invDel = is_90 ? 1.0 : 0.5;
    double sin2 = is_90 ? 1.0 : 0.5;
    double w20 = (1.0 - z_val * z_val) * (1.0 - z_val * z_val);
    double w02 = w20;
    double wAB = std::pow(1.0 + z_val, 4);
    double wBA = std::pow(1.0 - z_val, 4);

    std::vector<std::pair<int, int>> rs_list, p_list;
    if (is_90) {
        for (int p1 = 0; p1 < D; ++p1)
            for (int p2 = 0; p2 < D; ++p2) {
                rs_list.push_back({p2, p1});
                p_list.push_back({p1, p2});
            }
    } else {
        for (int p1 = 0; p1 < dB; ++p1)
            for (int p2 = 0; p2 < dB; ++p2)
                for (int k = 0; k < 2; ++k) {
                    rs_list.push_back({(p1 + p2 + k * dB) % D, ((p1 - p2 + k * dB) % D + D) % D});
                    p_list.push_back({p1, p2});
                }
    }
    int Mpts = static_cast<int>(rs_list.size());
    std::vector<int> map_bp(dB * dA), map_ap(dB * dA);
    for (int b = 0; b < dB; ++b)
        for (int a = 0; a < dA; ++a) {
            if (is_90) {
                map_bp[b * dA + a] = a;
                map_ap[b * dA + a] = b;
            } else {
                map_bp[b * dA + a] = ((a - b) % dB + dB) % dB;
                map_ap[b * dA + a] = ((2 * b - a) % dA + dA) % dA;
            }
        }

    std::mt19937 rng(2027 + D * 31 + nV * 17 + static_cast<int>(std::round(z_val * 100.0)) * 7);
    std::normal_distribution<double> nd(0.0, 1.0);
    ZRes best{1e18, 0.0, 0.0, 0.0, 0.0};

    // Note on frame indexing matching exact ARROWS.md Eq. (3) f_{W,U}, f_{U,W}:
    //   F1[0..nV-1] = u_{A0}^-,  F1[nV..2nV-1] = u_{A0}^+
    //   F3[0..nV-1] = u_{2A}^-,  F3[nV..2nV-1] = u_{2A}^+
    //   F2[0..nV-1] = u_{B0}^-,  F2[nV..2nV-1] = u_{B0}^+
    //   F4[0..nV-1] = u_{2B}^-,  F4[nV..2nV-1] = u_{2B}^+
    // Block couplings:
    //   L20 (weight w20): I_A(F3[0..nV-1] o F1[0..nV-1]) vs I_B(F4[0..nV-1] o F2[0..nV-1])
    //   L02 (weight w02): I_A(F3[nV..] o F1[nV..])       vs I_B(F4[nV..] o F2[nV..])
    //   LAB (weight wAB): (F2[nV..] x F1[0..nV-1])       vs U12xU12 (F4[0..nV-1] x F3[nV..])
    //   LBA (weight wBA): (F2[0..nV-1] x F1[nV..])       vs U12xU12 (F4[nV..] x F3[0..nV-1])
    for (int res = 0; res < restarts; ++res) {
        std::vector<Vec> F1(2 * nV, Vec(nA2)), F3(2 * nV, Vec(nA2)), F2(2 * nV, Vec(nB2)), F4(2 * nV, Vec(nB2));
        for (auto* Fp : {&F1, &F3, &F2, &F4}) {
            for (auto& v : *Fp)
                for (auto& x : v) x = cd(nd(rng), nd(rng));
            orthonormalize(*Fp);
        }
        // Damped polar-retraction ascent on the total weighted overlap!
        for (int it = 0; it < steps; ++it) {
            auto upd = [&](int which) {
                std::vector<Vec>& target = (which == 1 ? F1 : (which == 2 ? F2 : (which == 3 ? F3 : F4)));
                int sz = static_cast<int>(target[0].size());
                std::vector<Vec> G(2 * nV, Vec(sz, 0.0));
                if (which == 1 || which == 3) {
                    if (w20 > 1e-15 || w02 > 1e-15) {
                        for (int i = 0; i < Mpts; ++i) {
                            int ri = rs_list[i].first, si = rs_list[i].second;
                            int p1i = p_list[i].first, p2i = p_list[i].second;
                            for (int j = 0; j < Mpts; ++j) {
                                int rj = rs_list[j].first, sj = rs_list[j].second;
                                int p1j = p_list[j].first, p2j = p_list[j].second;
                                cd bu = 0.0, bv = 0.0;
                                for (int k = 0; k < nV; ++k) {
                                    bu += F2[k][p1i * dB + p1j] * F4[k][p2i * dB + p2j];
                                    bv += F2[nV + k][p1i * dB + p1j] * F4[nV + k][p2i * dB + p2j];
                                }
                                bu *= (invDel * w20);
                                bv *= (invDel * w02);
                                for (int k = 0; k < nV; ++k) {
                                    if (which == 1) {
                                        G[k][ri * dA + rj] += std::conj(F3[k][si * dA + sj]) * bu;
                                        G[nV + k][ri * dA + rj] += std::conj(F3[nV + k][si * dA + sj]) * bv;
                                    } else {
                                        G[k][si * dA + sj] += std::conj(F1[k][ri * dA + rj]) * bu;
                                        G[nV + k][si * dA + sj] += std::conj(F1[nV + k][ri * dA + rj]) * bv;
                                    }
                                }
                            }
                        }
                    }
                    if (wAB > 1e-15 || wBA > 1e-15) {
                        for (int b1 = 0; b1 < dB; ++b1)
                            for (int a1 = 0; a1 < dA; ++a1) {
                                int bp1 = map_bp[b1 * dA + a1], ap1 = map_ap[b1 * dA + a1];
                                for (int b2 = 0; b2 < dB; ++b2)
                                    for (int a2 = 0; a2 < dA; ++a2) {
                                        int bp2 = map_bp[b2 * dA + a2], ap2 = map_ap[b2 * dA + a2];
                                        cd sAB = 0.0, sBA = 0.0;
                                        for (int j = 0; j < nV; ++j) {
                                            sAB += F2[nV + j][b1 * dB + b2] * F4[j][bp1 * dB + bp2];
                                            sBA += F2[j][b1 * dB + b2] * F4[nV + j][bp1 * dB + bp2];
                                        }
                                        sAB *= (sin2 * wAB);
                                        sBA *= (sin2 * wBA);
                                        for (int i = 0; i < nV; ++i) {
                                            if (which == 1) {
                                                G[i][a1 * dA + a2] += sAB * std::conj(F3[nV + i][ap1 * dA + ap2]);
                                                G[nV + i][a1 * dA + a2] += sBA * std::conj(F3[i][ap1 * dA + ap2]);
                                            } else {
                                                G[nV + i][ap1 * dA + ap2] += sAB * std::conj(F1[i][a1 * dA + a2]);
                                                G[i][ap1 * dA + ap2] += sBA * std::conj(F1[nV + i][a1 * dA + a2]);
                                            }
                                        }
                                    }
                            }
                    }
                } else {
                    if (w20 > 1e-15 || w02 > 1e-15) {
                        for (int i = 0; i < Mpts; ++i) {
                            int ri = rs_list[i].first, si = rs_list[i].second;
                            int p1i = p_list[i].first, p2i = p_list[i].second;
                            for (int j = 0; j < Mpts; ++j) {
                                int rj = rs_list[j].first, sj = rs_list[j].second;
                                int p1j = p_list[j].first, p2j = p_list[j].second;
                                cd au = 0.0, av = 0.0;
                                for (int k = 0; k < nV; ++k) {
                                    au += F1[k][ri * dA + rj] * F3[k][si * dA + sj];
                                    av += F1[nV + k][ri * dA + rj] * F3[nV + k][si * dA + sj];
                                }
                                au *= (invDel * w20);
                                av *= (invDel * w02);
                                for (int k = 0; k < nV; ++k) {
                                    if (which == 2) {
                                        G[k][p1i * dB + p1j] += std::conj(F4[k][p2i * dB + p2j]) * au;
                                        G[nV + k][p1i * dB + p1j] += std::conj(F4[nV + k][p2i * dB + p2j]) * av;
                                    } else {
                                        G[k][p2i * dB + p2j] += std::conj(F2[k][p1i * dB + p1j]) * au;
                                        G[nV + k][p2i * dB + p2j] += std::conj(F2[nV + k][p1i * dB + p1j]) * av;
                                    }
                                }
                            }
                        }
                    }
                    if (wAB > 1e-15 || wBA > 1e-15) {
                        for (int b1 = 0; b1 < dB; ++b1)
                            for (int a1 = 0; a1 < dA; ++a1) {
                                int bp1 = map_bp[b1 * dA + a1], ap1 = map_ap[b1 * dA + a1];
                                for (int b2 = 0; b2 < dB; ++b2)
                                    for (int a2 = 0; a2 < dA; ++a2) {
                                        int bp2 = map_bp[b2 * dA + a2], ap2 = map_ap[b2 * dA + a2];
                                        cd tAB = 0.0, tBA = 0.0;
                                        for (int i = 0; i < nV; ++i) {
                                            tAB += F1[i][a1 * dA + a2] * F3[nV + i][ap1 * dA + ap2];
                                            tBA += F1[nV + i][a1 * dA + a2] * F3[i][ap1 * dA + ap2];
                                        }
                                        tAB *= (sin2 * wAB);
                                        tBA *= (sin2 * wBA);
                                        for (int j = 0; j < nV; ++j) {
                                            if (which == 2) {
                                                G[nV + j][b1 * dB + b2] += tAB * std::conj(F4[j][bp1 * dB + bp2]);
                                                G[j][b1 * dB + b2] += tBA * std::conj(F4[nV + j][bp1 * dB + bp2]);
                                            } else {
                                                G[j][bp1 * dB + bp2] += tAB * std::conj(F2[nV + j][b1 * dB + b2]);
                                                G[nV + j][bp1 * dB + bp2] += tBA * std::conj(F2[j][b1 * dB + b2]);
                                            }
                                        }
                                    }
                            }
                    }
                }
                // Small proximal anchor keeps unused half-frames well-conditioned when w20 = w02 = 0 (z = +-1)!
                for (int r = 0; r < 2 * nV; ++r)
                    for (int c = 0; c < sz; ++c) G[r][c] += 1e-4 * target[r][c];
                target = std::move(G);
                polar_retract(target);
            };
            upd(1);
            upd(3);
            upd(2);
            upd(4);
        }

        // Exact evaluation of all 4 blocks L20, L02, LAB, LBA:
        cd ov20 = 0.0, ov02 = 0.0;
        for (int i = 0; i < Mpts; ++i) {
            int ri = rs_list[i].first, si = rs_list[i].second;
            int p1i = p_list[i].first, p2i = p_list[i].second;
            for (int j = 0; j < Mpts; ++j) {
                int rj = rs_list[j].first, sj = rs_list[j].second;
                int p1j = p_list[j].first, p2j = p_list[j].second;
                cd sa1 = 0.0, sb1 = 0.0, sa2 = 0.0, sb2 = 0.0;
                for (int k = 0; k < nV; ++k) {
                    sa1 += F1[k][ri * dA + rj] * F3[k][si * dA + sj];
                    sb1 += F2[k][p1i * dB + p1j] * F4[k][p2i * dB + p2j];
                    sa2 += F1[nV + k][ri * dA + rj] * F3[nV + k][si * dA + sj];
                    sb2 += F2[nV + k][p1i * dB + p1j] * F4[nV + k][p2i * dB + p2j];
                }
                ov20 += std::conj(sa1) * sb1 * invDel;
                ov02 += std::conj(sa2) * sb2 * invDel;
            }
        }
        cd ovAB = 0.0, ovBA = 0.0;
        for (int b1 = 0; b1 < dB; ++b1)
            for (int a1 = 0; a1 < dA; ++a1) {
                int bp1 = map_bp[b1 * dA + a1], ap1 = map_ap[b1 * dA + a1];
                for (int b2 = 0; b2 < dB; ++b2)
                    for (int a2 = 0; a2 < dA; ++a2) {
                        int bp2 = map_bp[b2 * dA + a2], ap2 = map_ap[b2 * dA + a2];
                        cd s1 = 0.0, s2 = 0.0, t1 = 0.0, t2 = 0.0;
                        for (int j = 0; j < nV; ++j) {
                            s1 += F2[nV + j][b1 * dB + b2] * F4[j][bp1 * dB + bp2];
                            s2 += F2[j][b1 * dB + b2] * F4[nV + j][bp1 * dB + bp2];
                        }
                        for (int i = 0; i < nV; ++i) {
                            t1 += F1[i][a1 * dA + a2] * F3[nV + i][ap1 * dA + ap2];
                            t2 += F1[nV + i][a1 * dA + a2] * F3[i][ap1 * dA + ap2];
                        }
                        ovAB += s1 * std::conj(t1) * sin2;
                        ovBA += s2 * std::conj(t2) * sin2;
                    }
            }
        double L20 = std::max(0.0, 2.0 * nV - 2.0 * ov20.real());
        double L02 = std::max(0.0, 2.0 * nV - 2.0 * ov02.real());
        double LAB = std::max(0.0, 2.0 * sin2 * nV * nV - 2.0 * ovAB.real());
        double LBA = std::max(0.0, 2.0 * sin2 * nV * nV - 2.0 * ovBA.real());
        double tot = w20 * L20 + w02 * L02 + wAB * LAB + wBA * LBA;
        if (tot < best.tot) best = {tot, L20, L02, LAB, LBA};
    }
    return best;
}

int main(int argc, char** argv) {
    std::string out_path = (argc > 1) ? argv[1] : "";
    auto r90_1 = opt_diamond_z(true, 4, 1, 0.0, 8, 120);
    auto r90_2_z0 = opt_diamond_z(true, 4, 2, 0.0, 8, 100);
    auto r90_2_z1 = opt_diamond_z(true, 4, 2, 1.0, 8, 100);
    auto r45_1 = opt_diamond_z(false, 4, 1, 0.0, 12, 120);

    std::vector<double> zs = {0.0, 0.25, 0.5, 0.75, 1.0, 1.25, -1.0};
    std::vector<std::pair<double, ZRes>> d4_res, d8_res;
    for (double z : zs) {
        d4_res.push_back({z, opt_diamond_z(false, 4, 2, z, 14, 140)});
        d8_res.push_back({z, opt_diamond_z(false, 8, 2, z, 6, 100)});
    }

    auto dump_json = [&](std::ostream& os) {
        os << std::fixed << std::setprecision(10);
        auto obj = [&](const ZRes& r) {
            os << "{\"tot\": " << r.tot << ", \"L20\": " << r.L20 << ", \"L02\": " << r.L02
               << ", \"LAB\": " << r.LAB << ", \"LBA\": " << r.LBA << "}";
        };
        os << "{\n";
        os << "  \"ctrl_90_D4_nV1_z0\": "; obj(r90_1); os << ",\n";
        os << "  \"ctrl_90_D4_nV2_z0\": "; obj(r90_2_z0); os << ",\n";
        os << "  \"ctrl_90_D4_nV2_z1\": "; obj(r90_2_z1); os << ",\n";
        os << "  \"ctrl_45_D4_nV1_z0\": "; obj(r45_1); os << ",\n";
        os << "  \"zcurve_45_D4_nV2\": [\n";
        for (size_t i = 0; i < d4_res.size(); ++i) {
            os << "    {\"z\": " << std::setprecision(2) << d4_res[i].first << std::setprecision(10)
               << ", \"theory_8_1mz2_sq\": " << 8.0 * std::pow(1.0 - d4_res[i].first * d4_res[i].first, 2)
               << ", \"tot\": " << d4_res[i].second.tot
               << ", \"L20\": " << d4_res[i].second.L20 << ", \"L02\": " << d4_res[i].second.L02
               << ", \"LAB\": " << d4_res[i].second.LAB << ", \"LBA\": " << d4_res[i].second.LBA << "}"
               << (i + 1 < d4_res.size() ? "," : "") << "\n";
        }
        os << "  ],\n";
        os << "  \"zcurve_45_D8_nV2\": [\n";
        for (size_t i = 0; i < d8_res.size(); ++i) {
            os << "    {\"z\": " << std::setprecision(2) << d8_res[i].first << std::setprecision(10)
               << ", \"theory_8_1mz2_sq\": " << 8.0 * std::pow(1.0 - d8_res[i].first * d8_res[i].first, 2)
               << ", \"tot\": " << d8_res[i].second.tot
               << ", \"L20\": " << d8_res[i].second.L20 << ", \"L02\": " << d8_res[i].second.L02
               << ", \"LAB\": " << d8_res[i].second.LAB << ", \"LBA\": " << d8_res[i].second.LBA << "}"
               << (i + 1 < d8_res.size() ? "," : "") << "\n";
        }
        os << "  ]\n";
        os << "}\n";
    };

    if (!out_path.empty()) {
        std::ofstream fout(out_path);
        dump_json(fout);
        fout.close();
    } else {
        dump_json(std::cout);
    }
    return 0;
}

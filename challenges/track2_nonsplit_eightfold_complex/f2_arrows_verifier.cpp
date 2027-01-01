// C++20 Stiefel-Manifold & Exact Partial-Isometry Verifier for Wave 2l Thread 4l Frontier 2
// Verifies:
//   1. Positive control: 90-degree product diamond {0, (1,0), (0,1), Q^2} hits min ||2 f^2||^2 == 0.
//   2. Codim-2 parabolic multiplicity obstruction 2*nV*(1 - nV/Delta) vs exact rank-Delta unlock
//      on (1,0) vs (1,1) [Delta=2] and (1,0) vs (1,2) [Delta=5].
//   3. Joint 4-block Constant-Frobenius Monogamy obstruction on non-product 45-degree diamond
//      {0, (1,0), (1,1), Q^2} at D = 4, 8 and nV = 1, 2, 3 (matching 6 - 2*sqrt(2), 16 - 8*sqrt(2),
//      physical-sign floors 4 and 8, and TRACE_BOUND.md nV >= 3 wall).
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

void orthonormalize(std::vector<Vec>& F) {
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

void polar_retract(std::vector<Vec>& F) {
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
    for (int it = 0; it < 20; ++it) {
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

double opt_codim2_pair(int a, int b, int D, int nV, int restarts, int steps) {
    int Delta = a * a + b * b;
    int dA = D, dB = D / Delta;
    std::vector<std::pair<int, int>> rs_list, p_list;
    for (int p1 = 0; p1 < dB; ++p1) {
        for (int p2 = 0; p2 < dB; ++p2) {
            std::vector<std::pair<int, int>> pts;
            auto add_pt = [&](int r, int s) {
                r = ((r % D) + D) % D;
                s = ((s % D) + D) % D;
                for (auto& q : pts)
                    if (q.first == r && q.second == s) return;
                pts.push_back({r, s});
            };
            add_pt(p1 * a - p2 * b, p1 * b + p2 * a);
            int g1x = (dB * a) % D, g1y = (dB * b) % D;
            int g2x = ((-dB * b) % D + D) % D, g2y = (dB * a) % D;
            for (size_t idx = 0; idx < pts.size(); ++idx) {
                auto [x, y] = pts[idx];
                add_pt(x + g1x, y + g1y);
                add_pt(x + g2x, y + g2y);
            }
            for (auto& q : pts) {
                rs_list.push_back(q);
                p_list.push_back({p1, p2});
            }
        }
    }
    int Mpts = static_cast<int>(rs_list.size());
    double invDel = 1.0 / Delta;
    int nA2 = dA * dA, nB2 = dB * dB;
    std::mt19937 rng(42 + 100 * nV + D);
    std::normal_distribution<double> nd(0.0, 1.0);
    double best = 1e18;

    for (int res = 0; res < restarts; ++res) {
        std::vector<Vec> u1(nV, Vec(nA2)), u3(nV, Vec(nA2)), u2(nV, Vec(nB2)), u4(nV, Vec(nB2));
        for (auto* Fp : {&u1, &u3, &u2, &u4}) {
            for (auto& v : *Fp)
                for (auto& x : v) x = cd(nd(rng), nd(rng));
            orthonormalize(*Fp);
        }
        for (int it = 0; it < steps; ++it) {
            std::vector<cd> Bop(Mpts * Mpts, 0.0);
            for (int i = 0; i < Mpts; ++i) {
                int p1i = p_list[i].first, p2i = p_list[i].second;
                for (int j = 0; j < Mpts; ++j) {
                    int p1j = p_list[j].first, p2j = p_list[j].second;
                    cd s = 0.0;
                    for (int k = 0; k < nV; ++k) s += u2[k][p1i * dB + p1j] * u4[k][p2i * dB + p2j];
                    Bop[i * Mpts + j] = s * invDel;
                }
            }
            std::vector<Vec> G1(nV, Vec(nA2, 0.0)), G3(nV, Vec(nA2, 0.0));
            for (int i = 0; i < Mpts; ++i) {
                int ri = rs_list[i].first, si = rs_list[i].second;
                for (int j = 0; j < Mpts; ++j) {
                    int rj = rs_list[j].first, sj = rs_list[j].second;
                    cd bv = Bop[i * Mpts + j];
                    for (int k = 0; k < nV; ++k) G1[k][ri * dA + rj] += std::conj(u3[k][si * dA + sj]) * bv;
                }
            }
            u1 = std::move(G1);
            polar_retract(u1);

            for (int i = 0; i < Mpts; ++i) {
                int ri = rs_list[i].first, si = rs_list[i].second;
                for (int j = 0; j < Mpts; ++j) {
                    int rj = rs_list[j].first, sj = rs_list[j].second;
                    cd bv = Bop[i * Mpts + j];
                    for (int k = 0; k < nV; ++k) G3[k][si * dA + sj] += std::conj(u1[k][ri * dA + rj]) * bv;
                }
            }
            u3 = std::move(G3);
            polar_retract(u3);

            std::vector<cd> Aop(Mpts * Mpts, 0.0);
            for (int i = 0; i < Mpts; ++i) {
                int ri = rs_list[i].first, si = rs_list[i].second;
                for (int j = 0; j < Mpts; ++j) {
                    int rj = rs_list[j].first, sj = rs_list[j].second;
                    cd s = 0.0;
                    for (int k = 0; k < nV; ++k) s += u1[k][ri * dA + rj] * u3[k][si * dA + sj];
                    Aop[i * Mpts + j] = s * invDel;
                }
            }
            std::vector<Vec> G2(nV, Vec(nB2, 0.0)), G4(nV, Vec(nB2, 0.0));
            for (int i = 0; i < Mpts; ++i) {
                int p1i = p_list[i].first, p2i = p_list[i].second;
                for (int j = 0; j < Mpts; ++j) {
                    int p1j = p_list[j].first, p2j = p_list[j].second;
                    cd av = Aop[i * Mpts + j];
                    for (int k = 0; k < nV; ++k) G2[k][p1i * dB + p1j] += std::conj(u4[k][p2i * dB + p2j]) * av;
                }
            }
            u2 = std::move(G2);
            polar_retract(u2);

            for (int i = 0; i < Mpts; ++i) {
                int p1i = p_list[i].first, p2i = p_list[i].second;
                for (int j = 0; j < Mpts; ++j) {
                    int p1j = p_list[j].first, p2j = p_list[j].second;
                    cd av = Aop[i * Mpts + j];
                    for (int k = 0; k < nV; ++k) G4[k][p2i * dB + p2j] += std::conj(u2[k][p1i * dB + p1j]) * av;
                }
            }
            u4 = std::move(G4);
            polar_retract(u4);
        }
        cd ov = 0.0;
        for (int i = 0; i < Mpts; ++i) {
            int ri = rs_list[i].first, si = rs_list[i].second;
            int p1i = p_list[i].first, p2i = p_list[i].second;
            for (int j = 0; j < Mpts; ++j) {
                int rj = rs_list[j].first, sj = rs_list[j].second;
                int p1j = p_list[j].first, p2j = p_list[j].second;
                cd sa = 0.0, sb = 0.0;
                for (int k = 0; k < nV; ++k) {
                    sa += u1[k][ri * dA + rj] * u3[k][si * dA + sj];
                    sb += u2[k][p1i * dB + p1j] * u4[k][p2i * dB + p2j];
                }
                ov += std::conj(sa) * sb * invDel;
            }
        }
        double loss = 2.0 * nV - 2.0 * ov.real();
        best = std::min(best, std::max(0.0, loss));
    }
    return best;
}

struct DiamondRes {
    double tot, up, dn, e3, e4;
};

DiamondRes opt_full_diamond(bool is_90, int D, int nV, double eps_dn, double eps3, double eps4, int restarts, int steps) {
    int dA = D, dB = is_90 ? D : D / 2;
    int nA2 = dA * dA, nB2 = dB * dB;
    double invDel = is_90 ? 1.0 : 0.5;
    double sin2 = is_90 ? 1.0 : 0.5;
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
    std::mt19937 rng(777 + D * 13 + nV * 7 + (eps4 < 0 ? 99 : 0));
    std::normal_distribution<double> nd(0.0, 1.0);
    DiamondRes best{1e18, 0, 0, 0, 0};

    for (int res = 0; res < restarts; ++res) {
        std::vector<Vec> F1(2 * nV, Vec(nA2)), F3(2 * nV, Vec(nA2)), F2(2 * nV, Vec(nB2)), F4(2 * nV, Vec(nB2));
        for (auto* Fp : {&F1, &F3, &F2, &F4}) {
            for (auto& v : *Fp)
                for (auto& x : v) x = cd(nd(rng), nd(rng));
            orthonormalize(*Fp);
        }
        for (int it = 0; it < steps; ++it) {
            auto upd = [&](int which) {
                std::vector<Vec>& target = (which == 1 ? F1 : (which == 2 ? F2 : (which == 3 ? F3 : F4)));
                int sz = static_cast<int>(target[0].size());
                std::vector<Vec> G(2 * nV, Vec(sz, 0.0));
                if (which == 1 || which == 3) {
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
                            bu *= invDel;
                            bv *= (invDel * eps_dn);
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
                    for (int b1 = 0; b1 < dB; ++b1)
                        for (int a1 = 0; a1 < dA; ++a1) {
                            int bp1 = map_bp[b1 * dA + a1], ap1 = map_ap[b1 * dA + a1];
                            for (int b2 = 0; b2 < dB; ++b2)
                                for (int a2 = 0; a2 < dA; ++a2) {
                                    int bp2 = map_bp[b2 * dA + a2], ap2 = map_ap[b2 * dA + a2];
                                    cd s3 = 0.0, s4 = 0.0;
                                    for (int i = 0; i < nV; ++i) {
                                        s3 += F2[i][b1 * dB + b2] * F4[nV + i][bp1 * dB + bp2];
                                        s4 += F2[nV + i][b1 * dB + b2] * F4[i][bp1 * dB + bp2];
                                    }
                                    s3 *= (sin2 * eps3);
                                    s4 *= (sin2 * eps4);
                                    for (int j = 0; j < nV; ++j) {
                                        if (which == 1) {
                                            G[nV + j][a1 * dA + a2] += s3 * std::conj(F3[j][ap1 * dA + ap2]);
                                            G[j][a1 * dA + a2] += s4 * std::conj(F3[nV + j][ap1 * dA + ap2]);
                                        } else {
                                            G[j][ap1 * dA + ap2] += s3 * std::conj(F1[nV + j][a1 * dA + a2]);
                                            G[nV + j][ap1 * dA + ap2] += s4 * std::conj(F1[j][a1 * dA + a2]);
                                        }
                                    }
                                }
                        }
                } else {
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
                            au *= invDel;
                            av *= (invDel * eps_dn);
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
                    for (int b1 = 0; b1 < dB; ++b1)
                        for (int a1 = 0; a1 < dA; ++a1) {
                            int bp1 = map_bp[b1 * dA + a1], ap1 = map_ap[b1 * dA + a1];
                            for (int b2 = 0; b2 < dB; ++b2)
                                for (int a2 = 0; a2 < dA; ++a2) {
                                    int bp2 = map_bp[b2 * dA + a2], ap2 = map_ap[b2 * dA + a2];
                                    cd s3 = 0.0, s4 = 0.0;
                                    for (int j = 0; j < nV; ++j) {
                                        s3 += F1[nV + j][a1 * dA + a2] * F3[j][ap1 * dA + ap2];
                                        s4 += F1[j][a1 * dA + a2] * F3[nV + j][ap1 * dA + ap2];
                                    }
                                    s3 *= (sin2 * eps3);
                                    s4 *= (sin2 * eps4);
                                    for (int i = 0; i < nV; ++i) {
                                        if (which == 2) {
                                            G[i][b1 * dB + b2] += s3 * std::conj(F4[nV + i][bp1 * dB + bp2]);
                                            G[nV + i][b1 * dB + b2] += s4 * std::conj(F4[i][bp1 * dB + bp2]);
                                        } else {
                                            G[nV + i][bp1 * dB + bp2] += s3 * std::conj(F2[i][b1 * dB + b2]);
                                            G[i][bp1 * dB + bp2] += s4 * std::conj(F2[nV + i][b1 * dB + b2]);
                                        }
                                    }
                                }
                        }
                }
                for (int r = 0; r < 2 * nV; ++r)
                    for (int c = 0; c < sz; ++c) G[r][c] += 0.25 * target[r][c];
                target = std::move(G);
                polar_retract(target);
            };
            upd(1);
            upd(3);
            upd(2);
            upd(4);
        }
        cd ov_up = 0.0, ov_dn = 0.0, ov_e3 = 0.0, ov_e4 = 0.0;
        for (int i = 0; i < Mpts; ++i) {
            int ri = rs_list[i].first, si = rs_list[i].second;
            int p1i = p_list[i].first, p2i = p_list[i].second;
            for (int j = 0; j < Mpts; ++j) {
                int rj = rs_list[j].first, sj = rs_list[j].second;
                int p1j = p_list[j].first, p2j = p_list[j].second;
                cd au = 0.0, bu = 0.0, av = 0.0, bv = 0.0;
                for (int k = 0; k < nV; ++k) {
                    au += F1[k][ri * dA + rj] * F3[k][si * dA + sj];
                    bu += F2[k][p1i * dB + p1j] * F4[k][p2i * dB + p2j];
                    av += F1[nV + k][ri * dA + rj] * F3[nV + k][si * dA + sj];
                    bv += F2[nV + k][p1i * dB + p1j] * F4[nV + k][p2i * dB + p2j];
                }
                ov_up += std::conj(au) * bu * invDel;
                ov_dn += std::conj(av) * bv * invDel;
            }
        }
        for (int b1 = 0; b1 < dB; ++b1)
            for (int a1 = 0; a1 < dA; ++a1) {
                int bp1 = map_bp[b1 * dA + a1], ap1 = map_ap[b1 * dA + a1];
                for (int b2 = 0; b2 < dB; ++b2)
                    for (int a2 = 0; a2 < dA; ++a2) {
                        int bp2 = map_bp[b2 * dA + a2], ap2 = map_ap[b2 * dA + a2];
                        cd s3_b = 0.0, s3_a = 0.0, s4_b = 0.0, s4_a = 0.0;
                        for (int i = 0; i < nV; ++i) {
                            s3_b += std::conj(F2[i][b1 * dB + b2]) * std::conj(F4[nV + i][bp1 * dB + bp2]);
                            s4_b += std::conj(F2[nV + i][b1 * dB + b2]) * std::conj(F4[i][bp1 * dB + bp2]);
                        }
                        for (int j = 0; j < nV; ++j) {
                            s3_a += F1[nV + j][a1 * dA + a2] * F3[j][ap1 * dA + ap2];
                            s4_a += F1[j][a1 * dA + a2] * F3[nV + j][ap1 * dA + ap2];
                        }
                        ov_e3 += s3_b * s3_a;
                        ov_e4 += s4_b * s4_a;
                    }
            }
        double lu = std::max(0.0, 2.0 * nV - 2.0 * ov_up.real());
        double ld = std::max(0.0, 2.0 * nV - 2.0 * eps_dn * ov_dn.real());
        double l3 = std::max(0.0, sin2 * (2.0 * nV * nV - 2.0 * eps3 * ov_e3.real()));
        double l4 = std::max(0.0, sin2 * (2.0 * nV * nV - 2.0 * eps4 * ov_e4.real()));
        double tot = lu + ld + l3 + l4;
        if (tot < best.tot) best = {tot, lu, ld, l3, l4};
    }
    return best;
}

int main(int argc, char** argv) {
    std::string out_path = (argc > 1) ? argv[1] : "f2_cpp_receipt.json";
    std::ofstream out(out_path);
    out << std::fixed << std::setprecision(10);

    // 1. Positive control: 90-degree product diamond
    auto prod90 = opt_full_diamond(true, 2, 1, 1.0, 1.0, 1.0, 6, 400);

    // 2. Codim-2 parabolic law on (1,0) vs (1,1) [Delta=2] and (1,0) vs (1,2) [Delta=5]
    double d2_1 = opt_codim2_pair(1, 1, 8, 1, 8, 400);
    double d2_2 = opt_codim2_pair(1, 1, 8, 2, 8, 400);
    double d2_3 = opt_codim2_pair(1, 1, 8, 3, 8, 400);
    double d2_4 = opt_codim2_pair(1, 1, 8, 4, 8, 400);

    double d5_1 = opt_codim2_pair(1, 2, 25, 1, 4, 150);
    double d5_2 = opt_codim2_pair(1, 2, 25, 2, 4, 150);
    double d5_3 = opt_codim2_pair(1, 2, 25, 3, 4, 150);
    double d5_4 = opt_codim2_pair(1, 2, 25, 4, 4, 150);

    // 3. Full 4-block 45-degree non-product diamond (physical signs +1,+1,+1 AND flipped +1,+1,-1)
    auto np4_1_phys = opt_full_diamond(false, 4, 1, 1.0, 1.0,  1.0, 6, 400);
    auto np4_1_flip = opt_full_diamond(false, 4, 1, 1.0, 1.0, -1.0, 6, 400);
    auto np4_2_phys = opt_full_diamond(false, 4, 2, 1.0, 1.0,  1.0, 6, 400);
    auto np4_2_flip = opt_full_diamond(false, 4, 2, 1.0, 1.0, -1.0, 6, 400);
    auto np8_2_phys = opt_full_diamond(false, 8, 2, 1.0, 1.0,  1.0, 5, 350);
    auto np8_2_flip = opt_full_diamond(false, 8, 2, 1.0, 1.0, -1.0, 5, 350);
    auto np8_3_phys = opt_full_diamond(false, 8, 3, 1.0, 1.0,  1.0, 5, 350);
    auto np8_3_flip = opt_full_diamond(false, 8, 3, 1.0, 1.0, -1.0, 5, 350);

    out << "{\n";
    out << "  \"positive_control_90deg_product_D2_nV1\": {\"tot\": " << prod90.tot
        << ", \"up\": " << prod90.up << ", \"dn\": " << prod90.dn
        << ", \"e3\": " << prod90.e3 << ", \"e4\": " << prod90.e4 << "},\n";
    out << "  \"codim2_delta2_D8\": {\"nV1\": " << d2_1 << ", \"nV2\": " << d2_2
        << ", \"nV3\": " << d2_3 << ", \"nV4\": " << d2_4 << "},\n";
    out << "  \"codim2_delta5_D25\": {\"nV1\": " << d5_1 << ", \"nV2\": " << d5_2
        << ", \"nV3\": " << d5_3 << ", \"nV4\": " << d5_4 << "},\n";
    out << "  \"full_diamond_45deg\": {\n";
    auto dump = [&](const std::string& k, const DiamondRes& r, bool comma) {
        out << "    \"" << k << "\": {\"tot\": " << r.tot << ", \"up\": " << r.up
            << ", \"dn\": " << r.dn << ", \"e3\": " << r.e3 << ", \"e4\": " << r.e4 << "}"
            << (comma ? "," : "") << "\n";
    };
    dump("D4_nV1_phys", np4_1_phys, true);
    dump("D4_nV1_flip", np4_1_flip, true);
    dump("D4_nV2_phys", np4_2_phys, true);
    dump("D4_nV2_flip", np4_2_flip, true);
    dump("D8_nV2_phys", np8_2_phys, true);
    dump("D8_nV2_flip", np8_2_flip, true);
    dump("D8_nV3_phys", np8_3_phys, true);
    dump("D8_nV3_flip", np8_3_flip, false);
    out << "  }\n";
    out << "}\n";
    out.close();
    return 0;
}

#!/usr/bin/env python3
"""w6rsmall.py: small-coefficient members of grid16r next to the non-Koszul residual R, and the components of the
residual scheme V(w, D) (Wave 3h, Task 2 item 2).  Exact integer arithmetic (lib/w6hexa.py, lib/w6grid.py, lib/w6tri.py,
lib/w6quad.py); modular computations only where stated.

(A) WHY THE SMALL COUPLINGS FAILED (forced singular points over the column nodes).
grid16r (lib/w6quad.py, second half) is F = Q Q_2 Q_3 + c' prod A + l_4 B' with A = {l_1, l_2, l_3, n_1, n_2, n_3} and
B' = c_2 c' l_5 l_6 m_1 m_2 m_3 + l_1 l_2 Z.  The column nodes q = V(l_i, a', l_4, x) (i = 1, 2; a' in {l_3, n_1, n_2, n_3};
x one of the other eleven column forms) are points of P^4 whose image in the P^3 of the configuration (coordinates
y_1..y_4 = x_1..x_4, vertex (1 : 0 : 0 : 0 : 0)) is the point z = V(a', l_4, x) of P^3, which depends only on the coupling
data, not on the free parameters l_1, l_2, Q, M_10, M_11, sigma_0, mu_0, b.  At such a node c' prod A vanishes to second
order, and so does l_4 B' when x is a b-plane (or when a second b-plane passes through z).  Then grad F = grad (Q Q_2 Q_3)
on the line over q, and the cubic Q Q_2 Q_3 restricted to that line has the three roots E = r_1(z), r_2(z), r_3(z), with
    r_1 = tau_1 beta_ka,   r_2 = tau_2 beta_kb,   r_3 = eps_3 tau_3 beta_kc      (the kappa_eff-scaled quadrics),
because the corrections alpha kappa l_1 l_2 and mu_1 l_1 l_2 vanish at the node.  So X is singular over z as soon as two
of the r_k agree at z.  The coupling forms l_3, n_k = m_k + s_k L_1 with small coefficients pass through special points
of the twelve-plane configuration (points where two b and two c planes meet, triple points of the b-planes) at which two
of the r_k coincide: this is the mechanism behind the "20..24 singular points over special points at both primes" of
Wave 3g, Section 4(ii).  forced_double_roots(cd) lists these coincidences exactly; a coupling is admissible iff the
list is empty.  (When a', l_4, x are dependent, z is a line and the condition is tested along it.)

(B) THE COMPONENTS OF THE RESIDUAL SCHEME.  With M_02 = 0, M_01 = alpha l_1 l_2, w = M^T u, u = (Q, l_1 l_2 l_3, l_4 l_5 l_6),
D = L_1 Q_D - alpha l_4 l_1 l_2: on l_i = l_j = 0 (i in {1, 2}, j in {4, 5, 6}) one has w_2 = 0, w_1 = 0, w_0 = Q_D Q and
D = L_1 Q_D, so the six planted surfaces V(l_i, l_j, Q_D) = S_{Q_2}(a_i, b_j) are components of V(w, D) (Q_2 = Q_D + alpha
kappa l_1 l_2 agrees with Q_D on l_i = 0).  V(w, D) has degree 30 (the Hilbert polynomial is fixed by the degree type), so
the residual part R_nk = closure of V(w, D) minus the six surfaces has degree 18 when the six components are reduced.
residual_components() finds the planted components by ideal membership modulo p, jacobian_ranks_on_component() tests
generic reducedness (rank 3 of the Jacobian of (w_0, w_1, w_2, D) at random points of the component), and the class of
R_nk is [R] - sum of the six classes.  The brief's "intersection dimension between span([R]) and the planted grid span"
is then: 0 for the single class [R] (rank 37 = 36 + 1), and 6 for the span of all residual-type classes ([R], the six
components, [R_nk]), whose intersection with the grid span is spanned by the six planted components.
"""
from __future__ import annotations

import itertools
import json
import random
import sys
import time
from fractions import Fraction
from math import gcd
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import w6hexa as H  # noqa: E402
import w6grid as WG  # noqa: E402
import w6tri as WT  # noqa: E402
import w6quad as WQ  # noqa: E402
from hlib import from_json_poly, pclean, pdeg, pmul, rank_mod, vec_of, monomials, rref  # noqa: E402

X5SQ = WG.X5SQ
add, sub, mul, scale, is_zero = WG.add, WG.sub, WG.mul, WG.scale, WG.is_zero
P5 = (0, 0, 0, 0, 0, 6)
DATA = ROOT / "data"
COUPLINGS_CACHE = DATA / "w6_rsmall_couplings.json"


# ---------------------------------------------------------------------------------------------------------
# coupling data sets (cached)
# ---------------------------------------------------------------------------------------------------------
def load_couplings(compute_if_missing=True):
    """the 1168 coupling data sets of w6_quad_det.good_couplings (in the order of size), cached in data/"""
    if COUPLINGS_CACHE.exists():
        cds = json.loads(COUPLINGS_CACHE.read_text())
    else:
        if not compute_if_missing:
            raise FileNotFoundError(COUPLINGS_CACHE)
        sys.path.insert(0, str(ROOT))
        import w6_quad_det as QD
        cds = QD.good_couplings()
        COUPLINGS_CACHE.write_text(json.dumps(cds))
    for cd in cds:
        cd["cand"]["lines"] = [tuple(l) for l in cd["cand"]["lines"]]
    return cds


def coupling_size(cd):
    return max(abs(x) for x in cd["l3"] + cd["ell"] + cd["L1"])


def roles(cd):
    """the y-forms (integer 4-vectors) of a coupling: the row planes l_3, n_1, n_2, n_3, the column planes l_4, l_5, l_6,
    m_1, m_2, m_3 (b-planes) and c_1..c_6, and the three scaled quadrics r_k (4 x 4 rational matrices) in the order
    (Q, Q_2, Q_3) of the member"""
    c = cd["cand"]
    p, (q1, q2, q3) = c["p"], c["m"]
    rows = {"a3": list(cd["l3"]), "a4": list(cd["n"][0]), "a5": list(cd["n"][1]), "a6": list(cd["n"][2])}
    cols = {"b1": list(WQ.BY[p]), "b2": list(WQ.BY[cd["others"][0]]), "b3": list(WQ.BY[cd["others"][1]]),
            "b4": list(WQ.BY[q1]), "b5": list(WQ.BY[q2]), "b6": list(WQ.BY[q3])}
    for m in range(6):
        cols[WQ.CKEYS[m]] = list(WQ.CY[m])
    Mq = [WQ._quad4(q) for q in WQ.BETA_Y]
    tau1, tau2, tau3 = cd["tau"]
    r = {"Q": [[tau1 * x for x in row] for row in Mq[c["ka"]]], "Q2": [[tau2 * x for x in row] for row in Mq[cd["kb"]]],
         "Q3": [[cd["eps3"] * tau3 * x for x in row] for row in Mq[c["kc"]]]}
    return rows, cols, r


def _qval(M, z):
    return sum(M[i][j] * z[i] * z[j] for i in range(4) for j in range(4))


def _point3(f1, f2, f3):
    """the point of P^3 cut out by three y-forms (None if dependent)"""
    rk, K = H.left_kernel_Q([[f1[i], f2[i], f3[i]] for i in range(4)])
    if rk < 3:
        return None
    return tuple(K[0])


def column_node_points(cd):
    """z = V(a', l_4, x) for a' in {l_3, n_1, n_2, n_3} and x one of the other eleven column forms: dict (a', x) -> point
    (or the list of two spanning points of a line when the three forms are dependent)"""
    rows, cols, _ = roles(cd)
    out = {}
    for ak, a in rows.items():
        for xk, x in cols.items():
            if xk == "b1":
                continue
            rk, K = H.left_kernel_Q([[a[i], cols["b1"][i], x[i]] for i in range(4)])
            out[(ak, xk)] = tuple(K[0]) if rk == 3 else [tuple(v) for v in K]
    return out


def forced_double_roots(cd):
    """exact list of the column nodes over which two of the three quadric values agree (forced singular points of every
    member of the coupling); an entry is (a', x, kind, pair of quadric keys, point).  kind 'b': x is a b-plane; kind 'bc':
    x is a c-plane and a second b-plane passes through the point (then l_4 B' vanishes to second order as well);
    kind 'line': the three forms are dependent and the coincidence holds along the whole line."""
    rows, cols, r = roles(cd)
    bkeys = ["b2", "b3", "b4", "b5", "b6"]
    pts = column_node_points(cd)
    bad = []
    for (ak, xk), z in pts.items():
        if isinstance(z, list):
            # the three forms are dependent: the nodes fill a line of P^3, on which the binary quadrics r_k - r_k' have
            # two roots over the algebraic closure (or vanish identically): forced singular points in every case
            u, v = z
            for k1, k2 in itertools.combinations(r, 2):
                D = [[r[k1][i][j] - r[k2][i][j] for j in range(4)] for i in range(4)]
                coeffs = [_qval(D, u), 2 * sum(D[i][j] * u[i] * v[j] for i in range(4) for j in range(4)), _qval(D, v)]
                bad.append((ak, xk, "line" if all(c == 0 for c in coeffs) else "line_roots", (k1, k2), z))
            continue
        second_b = xk in bkeys or any(sum(cols[b][i] * z[i] for i in range(4)) == 0 for b in bkeys if b != xk)
        if not second_b:
            continue
        vals = {k: _qval(r[k], z) for k in r}
        for k1, k2 in itertools.combinations(r, 2):
            if vals[k1] == vals[k2]:
                bad.append((ak, xk, "b" if xk in bkeys else "bc", (k1, k2), z))
    return bad


def screen(cds, log=None):
    """the admissible couplings (no forced double root) with statistics"""
    good, stats = [], {"total": len(cds), "admissible": 0, "by_size_total": {}, "by_size_admissible": {}}
    t0 = time.time()
    for i, cd in enumerate(cds):
        s = coupling_size(cd)
        stats["by_size_total"][s] = stats["by_size_total"].get(s, 0) + 1
        bad = forced_double_roots(cd)
        if not bad:
            good.append(cd)
            stats["admissible"] += 1
            stats["by_size_admissible"][s] = stats["by_size_admissible"].get(s, 0) + 1
        if log and (i % 200 == 0):
            log(f"   screened {i} / {len(cds)}: admissible {stats['admissible']} ({time.time()-t0:.1f}s)")
    stats["by_size_total"] = dict(sorted(stats["by_size_total"].items()))
    stats["by_size_admissible"] = dict(sorted(stats["by_size_admissible"].items()))
    return good, stats


# ---------------------------------------------------------------------------------------------------------
# builder with small coefficients
# ---------------------------------------------------------------------------------------------------------
def rand_rows(rng, Z, lo, hi, tries=20000):
    rows = []
    for _ in range(tries):
        f = WG.rand_lin(rng, lo, hi)
        v = H.lin_coeffs(f)[:5]
        if v[0] != 0 and sum(1 for x in v if x) >= 3 and all(WQ.rows_compatible(v, H.lin_coeffs(g)[:5], Z) for g in rows):
            rows.append(f)
            if len(rows) == 2:
                return rows
    return None


def try_member(cd, rng, row_range=(-1, 1), quad_range=(-1, 1), m_range=(-1, 1), primes=(251, 1009), log=None, tag=""):
    """one attempt: draws the free parameters in the given ranges, builds the member (all identities asserted exactly),
    applies the exact general-position tests and the modular singular-point filter over the listed nodes; returns
    (design, member, filter record) or (None, None, record) with the reason"""
    sys.path.insert(0, str(ROOT))
    import w6_quad_det as QD
    from w6_quad_build import singular_over_points_all_y
    WQ.set_kappa(cd["kappa_eff"])
    Z = WQ.special_points_y()
    rows = rand_rows(rng, Z, *row_range)
    rec = {"tag": tag}
    if rows is None:
        rec["reason"] = "no compatible rows in range"
        return None, None, rec
    Q = H.gadd({X5SQ: 1}, WG.rand_quad5(rng, *quad_range))
    M10, M11 = WG.rand_lin(rng, *m_range), WG.rand_lin(rng, *m_range)
    sig0, mu0, b = rng.choice([0, 1, -1]), rng.choice([0, 1, -1]), rng.choice([1, -1])
    try:
        d, mem = WQ.build_16r(cd, rows[0], rows[1], Q, M10, M11, sig0=sig0, mu0=mu0, b=b, seed=None)
    except AssertionError as e:
        rec["reason"] = f"identity failed: {e}"
        return None, None, rec
    F = mem["F"]
    rec.update({"max_abs_coeff": max(abs(c) for c in F.values()), "monomials": len(F), "F_at_P5": F.get(P5, 0), "content": WG.content(F)})
    if rec["content"] != 1 or rec["F_at_P5"] == 0:
        rec["reason"] = "content or F(P_5)"
        return None, None, rec
    forms = {**mem["A"], **mem["B"]}
    if WT.hidden_pairs(forms, mem["surfaces"]):
        rec["reason"] = "hidden dependent planes"
        return None, None, rec
    old = dict(mem, quads={k: v for k, v in mem["quads"].items() if k != "E"})
    if WT.three_quadric_points_bad(d, old):
        rec["reason"] = "two quadrics agree over a row node (exact)"
        return None, None, rec
    pts = QD.special_points_16r(mem)
    sing = {p: singular_over_points_all_y(F, list(pts.values()), p) for p in primes}
    rec["singular_over_nodes_mod_p"] = sing
    if any(sing.values()):
        rec["reason"] = "singular over listed nodes modulo a prime"
        return None, None, rec
    mem["params"] = {"sig0": sig0, "mu0": mu0, "b": b}
    return d, mem, rec


def member_record(cd, d, mem, reds, primes, seed, attempt, stats, t_start, kind="grid16r_small"):
    """the JSON record of a member (same layout as w6_quad_det.build_R16R, plus the small-coefficient fields)"""
    J = H.to_json
    F = mem["F"]
    forms = {**mem["A"], **mem["B"]}
    old = dict(mem, quads={k: v for k, v in mem["quads"].items() if k != "E"})
    surfaces = []
    for (name, a, bb, qk) in mem["surfaces"]:
        if qk == "E":
            Pa, Pb, PQ = mem["newcof"][name]
        else:
            Pa, Pb, PQ = WT.cofactors16tt(d, old, a, bb, qk)
        chk = add(mul(forms[a], Pa), mul(forms[bb], Pb), mul(mem["quads"][qk], PQ))
        assert is_zero(sub(chk, F)), f"cofactor identity fails for {name}"
        surfaces.append({"name": name, "a": a, "b": bb, "q": qk, "cof": [J(Pa), J(Pb), J(PQ)]})
    maxc = max(abs(c) for c in F.values())
    out = {"kind": "grid16r", "variant": kind, "seed": seed, "attempt": attempt, "primes": list(primes),
           "profile": "grid16tt (two complete rows and one complete column on three quadrics inside the deg(D) = 3 determinantal family) whose two rows "
                      "carry the six new columns c_1..c_6 of the twelve-plane configuration on a fourth quadric E, plus the determinantal residual R; "
                      "small-coefficient member (Wave 3h)",
           "degree_type": {"u": [2, 3, 3], "M": [[2, 2, 1], [1, 1, 0], [1, 1, 0]], "w": [4, 4, 3], "D": 3, "g": [2, 2, 3], "h": 3},
           "forms": {k: J(v) for k, v in forms.items()}, "quads": {k: J(v) for k, v in mem["quads"].items()},
           "coupling": {k: v for k, v in cd.items()}, "match": mem["match"], "t": [J(x) for x in mem["t"]], "WE": J(mem["WE"]),
           "Q": J(d["Q"]), "L0": J(d["L0"]), "L1": J(d["L1"]), "beta": d["beta"], "c2": d["c2"], "alpha": d["alpha"],
           "l": [J(f) for f in d["l"]], "m": [J(f) for f in d["m"]], "M10": J(d["M"][1][0]), "M11": J(d["M"][1][1]), "M00": J(d["M"][0][0]),
           "u": [J(f) for f in d["u"]], "M": [[J(f) for f in r] for r in d["M"]], "w": [J(f) for f in d["w"]], "D": J(d["D"]),
           "par": mem["par"], "mu1": mem["mu1"], "ell": J(mem["ell"]), "ca": mem["ca"], "cb": mem["cb"], "cq": mem["cq"],
           "K4p": J(mem["K4p"]), "Bp": J(mem["Bp"]), "K4r": J(mem["K4r"]),
           "g": [J(f) for f in mem["g"]], "h": J(mem["h"]), "v": [J(f) for f in mem["v"]], "F": J(F),
           "F_content": 1, "F_max_abs_coeff": maxc, "F_monomials": len(F), "F_at_P5": F.get(P5, 0),
           "coefficient_profile": {"rows": [max(abs(c) for c in f.values()) for f in d["l"][:2]], "Q": max(abs(c) for c in d["Q"].values()),
                                   "M10_M11": [max(abs(c) for c in d["M"][1][0].values()), max(abs(c) for c in d["M"][1][1].values())],
                                   "coupling_forms": coupling_size(cd), "params": mem.get("params")},
           "surfaces": surfaces, "n_surfaces": len(surfaces), "search_rejections": dict(stats),
           "reductions": {str(p): reds[p] for p in primes}, "even_vars": [5], "elapsed_s": round(time.time() - t_start, 1)}
    return out


# ---------------------------------------------------------------------------------------------------------
# the residual scheme V(w, D): planted components, reducedness, class of the non-Koszul part
# ---------------------------------------------------------------------------------------------------------
def ideal_member(f, gens, p):
    """exact membership of the form f in the ideal (gens) modulo p, in the degree of f"""
    d = pdeg(f)
    cols = []
    for g in gens:
        dg = pdeg(g)
        if dg > d:
            continue
        for m in monomials(d - dg):
            cols.append(vec_of(pmul(g, {m: 1}, p), d, p))
    if not cols:
        return not pclean(f, p)
    A = np.array(cols, dtype=np.int64).T
    b = vec_of(f, d, p)
    aug = np.hstack([A, b.reshape(-1, 1)]) % p
    R, piv = rref(aug, p)
    return A.shape[1] not in piv


def residual_components(con, p):
    """the planted surfaces on which all of w_0, w_1, w_2, D vanish modulo p (components of the scheme V(w, D))"""
    P = from_json_poly
    w, D = [P(f) for f in con["w"]], P(con["D"])
    out = []
    for s in con["surfaces"]:
        gens = [P(con["forms"][s["a"]]), P(con["forms"][s["b"]]), P(con["quads"][s["q"]])]
        if all(ideal_member(f, gens, p) for f in w + [D]):
            out.append(s["name"])
    return out


def _sqrt_mod(a, p):
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    # Tonelli-Shanks
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = next(x for x in range(2, p) if pow(x, (p - 1) // 2, p) == p - 1)
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, tt = 0, t
        while tt != 1:
            tt = tt * tt % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, b * b % p, t * b * b % p, r * b % p
    return r


def _eval6(f, x, p):
    tot = 0
    for mm, c in f.items():
        t = c % p
        for i in range(6):
            if mm[i]:
                t = t * pow(x[i], mm[i], p) % p
        tot = (tot + t) % p
    return tot


def _partials(f, p):
    out = [dict() for _ in range(6)]
    for mm, c in f.items():
        for j in range(6):
            if mm[j]:
                m2 = list(mm)
                m2[j] -= 1
                out[j][tuple(m2)] = (out[j].get(tuple(m2), 0) + c * mm[j]) % p
    return out


def random_points_on_surface(a, b, Qf, p, rng, n, tries=5000):
    """random F_p-points of V(a, b, Q) in P(1^5, 2), Q = e x_5^2 + q: solve the two linear forms, then x_5^2 = -q / e"""
    ca, cb = [c % p for c in H.lin_coeffs(a)[:5]], [c % p for c in H.lin_coeffs(b)[:5]]
    e, q = WT.quad_parts(Qf)
    e %= p
    pts = []
    for _ in range(tries):
        x = [rng.randrange(p) for _ in range(5)]
        # impose a(x) = b(x) = 0 by solving for two coordinates (Gaussian elimination on the 2 x 5 system)
        Mx = np.array([ca, cb], dtype=np.int64) % p
        R, piv = rref(Mx, p)
        if len(piv) < 2:
            return pts
        free = [i for i in range(5) if i not in piv]
        for i in free:
            pass
        xv = [0] * 5
        for i in free:
            xv[i] = x[i]
        for r_, c_ in enumerate(piv):
            xv[c_] = (-sum(int(R[r_][i]) * xv[i] for i in free)) % p
        if not any(xv):
            continue
        qv = sum(c * pow(xv[mm.index(max(mm))], 1, p) for mm, c in {}.items())  # placeholder (unused)
        val = 0
        for mm, c in q.items():
            t = c % p
            for i in range(5):
                if mm[i]:
                    t = t * pow(xv[i], mm[i], p) % p
            val = (val + t) % p
        y = (-val * pow(e, p - 2, p)) % p
        s = _sqrt_mod(y, p)
        if s is None:
            continue
        pts.append(xv + [s])
        if len(pts) == n:
            break
    return pts


def jacobian_ranks_on_component(con, s, p, n_points=6, seed=1):
    """ranks of the Jacobian matrix of (w_0, w_1, w_2, D) at random F_p-points of the planted component s = V(l_i, l_j, Q_D)
    (a dict with keys a, b, q).  Rank 3 means the scheme V(w, D) is smooth of dimension 2 there, so the component is reduced
    (multiplicity 1 in the fundamental cycle); one such point suffices.  The rank drops to 2 exactly on the curves where the
    component meets the other components: with l_i = l_j = Q_D = 0 the Jacobian rows are Q dQ_D, l_i' (alpha Q + M_11 l_3) dl_i
    + M_21 l_j' l_j'' dl_j, l_i' l_3 dl_i + c_2 l_j' l_j'' dl_j, L_1 dQ_D (i' the other row, j', j'' the other two of l_4, l_5, l_6),
    whose 2 x 2 determinant is l_i' l_j' l_j'' (c_2 alpha Q + L_1 l_3).  Returns a list of dicts {rank, on_other_component,
    on_quartic_curve, Q_and_L1_zero}: every rank-2 point must carry one of the three flags."""
    P = from_json_poly
    rng = random.Random(seed)
    gens = [P(f) for f in con["w"]] + [P(con["D"])]
    parts = [_partials(f, p) for f in gens]
    pts = random_points_on_surface(P(con["forms"][s["a"]]), P(con["forms"][s["b"]]), P(con["quads"][s["q"]]), p, rng, n_points)
    other_rows = [P(con["forms"][k]) for k in ("a1", "a2") if k != s["a"]]
    other_cols = [P(con["forms"][k]) for k in ("b1", "b2", "b3") if k != s["b"]]
    # the design data from the reduction file: Q = quads["Q"], l_3 = forms["a3"], c_2 = M_22, L_1 = c_2 M_11 - M_21, alpha = M_01 / (l_1 l_2)
    Q, l3 = P(con["quads"]["Q"]), P(con["forms"]["a3"])
    Mred = [[P(f) for f in r] for r in con["M"]]
    c2 = Mred[2][2].get((0, 0, 0, 0, 0, 0), 0) % p
    from hlib import padd, pscale
    L1 = padd(pscale(Mred[1][1], c2, p), Mred[2][1], p, p - 1)
    l12 = pmul(P(con["forms"]["a1"]), P(con["forms"]["a2"]), p)
    m0 = next(iter(l12))
    alpha = (Mred[0][1].get(m0, 0) * pow(l12[m0], p - 2, p)) % p
    assert pclean(padd(Mred[0][1], pscale(l12, alpha, p), p, p - 1), p) == {}, "M_01 is not a multiple of l_1 l_2"
    c2a = (c2 * alpha) % p
    out = []
    for x in pts:
        assert all(_eval6(f, x, p) == 0 for f in gens), "the generators do not vanish at a point of the component"
        Jm = np.array([[_eval6(parts[i][j], x, p) for j in range(6)] for i in range(4)], dtype=np.int64)
        rk = int(rank_mod(Jm, p))
        qv, lv, l3v = _eval6(Q, x, p), _eval6(L1, x, p), _eval6(l3, x, p)
        rec = {"rank": rk, "on_other_component": any(_eval6(f, x, p) == 0 for f in other_rows + other_cols),
               "on_quartic_curve": (c2a * qv + lv * l3v) % p == 0, "Q_and_L1_zero": qv == 0 and lv == 0}
        out.append(rec)
    return out


def component_reduced(ranks):
    """verdict from jacobian_ranks_on_component: rank 3 at some point (hence generically reduced), rank never above 3, and
    every rank-2 point lies on one of the explained curves"""
    rks = [r["rank"] for r in ranks]
    return bool(ranks) and 3 in rks and max(rks) == 3 and all(r["on_other_component"] or r["on_quartic_curve"] or r["Q_and_L1_zero"] for r in ranks if r["rank"] < 3)


def span_analysis(cls, con, p):
    """ranks in R(F)_12^{tau = +1} from a stored class file: grid span, R, the residual-type span and intersections"""
    nf = {n: np.array(v, dtype=np.int64) for n, v in cls["nf_odd"].items()}
    surf = [s["name"] for s in con["surfaces"]]
    comps = con.get("residual_components", {}).get(str(p)) or []

    def rk(names, extra=()):
        rows = [nf[n] for n in names] + list(extra)
        if not rows:
            return 0
        return int(rank_mod(np.array(rows, dtype=np.int64) % p, p))
    R = nf["R"]
    Rnk = (R - sum(nf[c] for c in comps)) % p if comps else None
    out = {"rank_grid": rk(surf), "rank_R": rk(["R"]), "rank_grid_plus_R": rk(surf + ["R"]),
           "intersection_single_R": rk(surf) + rk(["R"]) - rk(surf + ["R"]),
           "components": comps, "rank_components": rk(comps),
           "rank_residual_type_span": rk(["R"] + comps, [Rnk] if Rnk is not None else ()),
           "rank_grid_plus_residual_type_span": rk(surf + ["R"], [Rnk] if Rnk is not None else ())}
    out["intersection_residual_type_span"] = out["rank_residual_type_span"] + out["rank_grid"] - out["rank_grid_plus_residual_type_span"]
    if Rnk is not None:
        out["rank_grid_plus_Rnk"] = rk(surf, [Rnk])
        out["Rnk_in_grid_span"] = out["rank_grid_plus_Rnk"] == out["rank_grid"]
        out["Rnk_nonzero"] = bool(np.any(Rnk % p))
    return out


# =========================================================================================================
# (C) grid16e: the uncoupled design.  grid16t (lib/w6tri.py: rows l_1, l_2 on the three quadrics Q, Q_D, rho and the
#     column l_4 on Q, with R) whose three row quadrics are Q = E - t_1, Q_D = E - t_2, rho = e_rho E - t_3 with
#     t_k = tau_k beta_(k) the scaled quadrics of the twelve-plane identity and tau_1 tau_2 tau_3 = c' ; the columns are
#     the six b-planes.  Then modulo (l_i, E):  F = c_2 (-t_1)(-t_2)(-t_3) + c_2 c' prod b = c_2 c' (prod b - beta_1 beta_2 beta_3)
#     = c_2 c' prod c, so the two rows carry the twelve surfaces T(l_i, c_m) = V(l_i, c_m, E) on the fourth quadric E:
#         F = E W + c_2 c' prod c + l_1 l_2 K_4,   W = c_2 [e_rho E^2 - (t_3 + e_rho t_1 + e_rho t_2) E + t_1 t_3 + t_2 t_3 + e_rho t_1 t_2].
#     52 surfaces (36 + 12 on the rows, 4 on the column l_4), predicted rank 33 (grid16r: 36; grid16tt: 26; grid16t: 23).
#     No coupling: rho = M_00 is free in grid16t, and l_3, L_1 are free linear forms, so every form can be small and the
#     column nodes can be placed away from the coincidence points of the quadrics.
# =========================================================================================================
def raw_betas():
    Y = WQ.default_Y()
    out = []
    for q in WQ.BETA_Y:
        f = {}
        for (i, j), cc in q.items():
            f = add(f, scale(mul(Y[i], Y[j]), cc))
        out.append(f)
    return out


def build_16e(rl, l1, l2, l3, L1, E, M10, M11, c2, alpha, cp, b, mu0, mu1, erho, tau, sgn, seed=None):
    """rl: role dict {p, others (2), m (3), ka, kb, kc} (indices of the b-planes in WQ.BY for l_4, (l_5, l_6), (m_1, m_2, m_3)
    and raw indices of the three quadrics).  tau: three signs with product cp.  Returns (design, member) with all
    identities asserted exactly: F = c_2 Q Q_D rho + c_2 c' prod B + l_1 l_2 K_4 = E W + c_2 c' prod c + l_1 l_2 K_4."""
    assert tau[0] * tau[1] * tau[2] == cp and erho in (1, -1) and c2 in (1, -1) and alpha in (1, -1, 2, -2)
    betas = raw_betas()
    t1, t2, t3 = scale(betas[rl["ka"]], tau[0]), scale(betas[rl["kb"]], tau[1]), scale(betas[rl["kc"]], tau[2])
    Q, QD, rho = sub(E, t1), sub(E, t2), sub(scale(E, erho), t3)
    l4 = WQ.yform(WQ.BY[rl["p"]])
    l5, l6 = WQ.yform(WQ.BY[rl["others"][0]]), WQ.yform(WQ.BY[rl["others"][1]])
    ms = [WQ.yform(WQ.BY[q]) for q in rl["m"]]
    d = WT.design16t_from_parts(Q, [l1, l2, l3, l4, l5, l6], ms, L1, list(sgn), c2, alpha, QD, M10, M11, seed=seed)
    d["kind"] = "grid16e"
    theta = {"cp": cp, "b": b, "lamp": {}, "t": {}, "rho": rho, "s0": 0, "s1": 0, "mu0": mu0, "mu1": mu1}
    mem = WT.member16t(d, theta)                                   # asserts F = c_2 Q Q_D rho + c_2 c' prod B + l_1 l_2 K_4
    F = mem["F"]
    Cf = {WQ.CKEYS[m]: WQ.yform(WQ.CY[m]) for m in range(6)}
    W = scale(add(scale(mul(E, E), erho), scale(mul(E, add(t3, scale(t1, erho), scale(t2, erho))), -1), mul(t1, t3), mul(t2, t3), scale(mul(t1, t2), erho)), c2)
    l12 = mul(l1, l2)
    assert is_zero(sub(add(mul(E, W), scale(mul(*Cf.values()), c2 * cp), mul(l12, mem["K4"])), F)), "F != E W + c_2 c' prod c + l_1 l_2 K_4"
    key_of = {rl["ka"]: "Q", rl["kb"]: "QD", rl["kc"]: "rho"}
    bkey_to_j = {"b1": rl["p"], "b2": rl["others"][0], "b3": rl["others"][1], "b4": rl["m"][0], "b5": rl["m"][1], "b6": rl["m"][2]}
    match = {WQ.CKEYS[m]: {bk: key_of[WQ.KMAP[j][m]] for bk, j in bkey_to_j.items()} for m in range(6)}
    newsurf, newcof = [], {}
    for a_key, other in (("a1", l2), ("a2", l1)):
        for ck in WQ.CKEYS:
            Pa = mul(other, mem["K4"])
            Pc = scale(mul(*[Cf[x] for x in WQ.CKEYS if x != ck]), c2 * cp)
            assert is_zero(sub(add(mul(mem["A"][a_key], Pa), mul(Cf[ck], Pc), mul(E, W)), F)), f"cofactor identity fails for T({a_key},{ck})"
            newsurf.append((f"T({a_key},{ck})", a_key, ck, "E"))
            newcof[f"T({a_key},{ck})"] = (Pa, Pc, W)
    mem["quads"] = dict(mem["quads"], E=E)
    mem["B"] = dict(mem["B"], **Cf)
    mem["surfaces"] = list(mem["surfaces"]) + newsurf
    kappa_eff = [0, 0, 0]
    kappa_eff[rl["ka"]], kappa_eff[rl["kb"]], kappa_eff[rl["kc"]] = tau[0], tau[1], tau[2] * erho
    mem.update({"kind": "grid16e", "E": E, "W": W, "C": Cf, "t": [t1, t2, t3], "match": match, "newcof": newcof, "roles": dict(rl),
                "tau": list(tau), "erho": erho, "kappa_eff": kappa_eff, "params": {"c2": c2, "alpha": alpha, "cp": cp, "b": b, "mu0": mu0, "mu1": mu1, "erho": erho, "sgn": list(sgn)}})
    return d, mem


def cofactors_16e(d, mem, a_key, b_key, qk):
    """(P_a, P_b, P_Q) of a surface of grid16e (asserted)"""
    if qk == "E":
        return mem["newcof"][f"T({a_key},{b_key})"]
    old = dict(mem, quads={k: v for k, v in mem["quads"].items() if k != "E"})      # the three-quadric cofactors use Q, Q_D, rho only
    return WT.cofactors16t(d, old, a_key, b_key, qk)


def _pt_value(G, pt):
    return WT.ev5(G, pt, 0)


def member_nodes(mem):
    """all nodes of the planted configuration (points of P^4 cut out by two row forms and two column forms, or by one row,
    one column and two further forms of the design), plus the vertex; dict label -> integer point"""
    forms = {**mem["A"], **mem["B"]}
    vec = {k: H.lin_coeffs(forms[k])[:5] for k in forms}
    rows = [k for k in forms if k[0] == "a"]
    cols = [k for k in forms if k[0] in "bc"]
    pts = {}
    for (a, a2) in itertools.combinations(rows, 2):
        for (c, c2) in itertools.combinations(cols, 2):
            pt = WT.det4([vec[a], vec[a2], vec[c], vec[c2]])
            if pt is not None:
                pts[f"{a},{a2},{c},{c2}"] = pt
    pts["vertex"] = [1, 0, 0, 0, 0]
    return pts


def member_column_double_roots(mem):
    """exact test at every column node V(l_i, a', l_4, x), a' in {l_3, n_1, n_2, n_3}: the three row-quadric roots
    E = t_1, t_2, t_3 / e_rho must be pairwise distinct when x is a b-plane or a second b-plane passes through the node
    (there all terms of F other than c_2 Q Q_D rho vanish to second order, or the surviving first-order term is
    l_i K_4 with K_4 = Q (...) vanishing whenever Q does).  Returns the list of failures."""
    forms = {**mem["A"], **mem["B"]}
    vec = {k: H.lin_coeffs(forms[k])[:5] for k in forms}
    bkeys = ["b2", "b3", "b4", "b5", "b6"]
    t1, t2, t3 = mem["t"]
    er = mem["erho"]
    bad = []
    for ai in ("a1", "a2"):
        for ak in ("a3", "a4", "a5", "a6"):
            for xk in [k for k in forms if k[0] in "bc" and k != "b1"]:
                pt = WT.det4([vec[ai], vec[ak], vec["b1"], vec[xk]])
                if pt is None:
                    bad.append((ai, ak, xk, "dependent"))
                    continue
                second_b = xk in bkeys or any(sum(vec[bk][i] * pt[i] for i in range(5)) == 0 for bk in bkeys if bk != xk)
                if not second_b:
                    continue
                r = [_pt_value(t1, pt), _pt_value(t2, pt), Fraction(_pt_value(t3, pt), er)]
                if r[0] == r[1] or r[0] == r[2] or r[1] == r[2]:
                    bad.append((ai, ak, xk, "double root", [str(x) for x in r]))
    return bad


def yform_avoiding(rng, Z, lo, hi, extra_conditions=(), tries=4000):
    """a random y-form (coefficients of y_1..y_4 in [lo, hi], no x_0 term) that vanishes at no special point of Z and
    satisfies the extra conditions (callables on the coefficient 4-vector)"""
    for _ in range(tries):
        v = [rng.randint(lo, hi) for _ in range(4)]
        if not any(v):
            continue
        if any(sum(v[i] * z[i] for i in range(4)) == 0 for z in Z):
            continue
        if all(cond(v) for cond in extra_conditions):
            return v
    return None


def try_member_16e(rng, rl=None, ranges=None, primes=(251, 1009), tag="", row_tries=3000):
    """one attempt of the small-coefficient grid16e member: draws roles, signs and the free forms in the given ranges
    (l_3 and L_1 are y-forms chosen so that l_3 and the three n_k = m_k + s_k L_1 avoid every special point of the
    configuration, which places all column nodes away from the coincidence points of the quadrics), builds (exact),
    tests general position, the row special points, the column double roots and the modular singular-point filter over
    all nodes; returns (design, member, record) or (None, None, record)"""
    sys.path.insert(0, str(ROOT))
    from w6_quad_build import singular_over_points_all_y
    ranges = ranges or {"rows": (-2, 2), "l3": (-2, 2), "L1": (-3, 3), "quad": (-1, 1), "m": (-1, 1)}
    rec = {"tag": tag}
    if rl is None:
        p = rng.randrange(6)
        rest = [j for j in range(6) if j != p]
        rng.shuffle(rest)
        ks = [0, 1, 2]
        rng.shuffle(ks)
        rl = {"p": p, "others": sorted(rest[:2]), "m": rest[2:], "ka": ks[0], "kb": ks[1], "kc": ks[2]}
    rec["roles"] = rl
    cp = rng.choice([1, -1])
    tau = [rng.choice([1, -1]), rng.choice([1, -1])]
    tau.append(cp * tau[0] * tau[1])
    erho = rng.choice([1, -1])
    kappa_eff = [0, 0, 0]
    kappa_eff[rl["ka"]], kappa_eff[rl["kb"]], kappa_eff[rl["kc"]] = tau[0], tau[1], tau[2] * erho
    if kappa_eff[0] == kappa_eff[1] == kappa_eff[2]:
        rec["reason"] = "scalings (1,1,1)"
        return None, None, rec
    WQ.set_kappa(kappa_eff)
    Z = WQ.special_points_y()
    cols = [list(WQ.BY[j]) for j in range(6)] + [list(c) for c in WQ.CY]
    sgn = [rng.choice([1, -1]) for _ in range(3)]
    ms = [list(WQ.BY[q]) for q in rl["m"]]

    def not_in_pencils(v):
        # v must not lie in the pencil spanned by l_4 and another column plane (else a column node is a line)
        l4 = list(WQ.BY[rl["p"]])
        return all(WG.rank_Q([v, l4, x]) == 3 for x in cols if x != l4)
    l3v = yform_avoiding(rng, Z, *ranges["l3"], extra_conditions=(not_in_pencils,))
    if l3v is None:
        rec["reason"] = "no admissible l_3 in range"
        return None, None, rec

    def nk_ok(v):
        for k in range(3):
            n = [ms[k][i] + sgn[k] * v[i] for i in range(4)]
            if not any(n) or any(sum(n[i] * z[i] for i in range(4)) == 0 for z in Z) or not not_in_pencils(n):
                return False
        return True
    L1v = yform_avoiding(rng, [], *ranges["L1"], extra_conditions=(nk_ok,))
    if L1v is None:
        rec["reason"] = "no admissible L_1 in range"
        return None, None, rec
    rows = rand_rows(rng, Z, *ranges["rows"], tries=row_tries)
    if rows is None:
        rec["reason"] = "no compatible rows in range"
        return None, None, rec
    l3, L1 = WQ.yform(l3v), WQ.yform(L1v)
    E = H.gadd({X5SQ: 1}, WG.rand_quad5(rng, *ranges["quad"]))
    M10, M11 = WG.rand_lin(rng, *ranges["m"]), WG.rand_lin(rng, *ranges["m"])
    c2, alpha, b = rng.choice([1, -1]), rng.choice([1, -1]), rng.choice([1, -1])
    mu1 = c2 * erho * alpha                                                   # the three roots over the vertex stay apart
    mu0 = rng.choice([0, 1, -1])
    try:
        d, mem = build_16e(rl, rows[0], rows[1], l3, L1, E, M10, M11, c2, alpha, cp, b, mu0, mu1, erho, tau, sgn)
    except AssertionError as e:
        rec["reason"] = f"identity failed: {e}"
        return None, None, rec
    F = mem["F"]
    J = H.to_json
    rec.update({"max_abs_coeff": max(abs(c) for c in F.values()), "monomials": len(F), "F_at_P5": F.get(P5, 0), "content": WG.content(F),
                "recipe": {"roles": rl, "tau": tau, "erho": erho, "sgn": sgn, "c2": c2, "alpha": alpha, "cp": cp, "b": b, "mu0": mu0, "mu1": mu1,
                           "l1": J(rows[0]), "l2": J(rows[1]), "l3": J(l3), "L1": J(L1), "E": J(E), "M10": J(M10), "M11": J(M11)}})
    if rec["content"] != 1 or rec["F_at_P5"] == 0:
        rec["reason"] = "content or F(P_5)"
        return None, None, rec
    forms = {**mem["A"], **mem["B"]}
    if WT.hidden_pairs(forms, mem["surfaces"]):
        rec["reason"] = "hidden dependent planes"
        return None, None, rec
    old = dict(mem, quads={k: v for k, v in mem["quads"].items() if k != "E"})
    if WT.three_quadric_points_bad(d, old):
        rec["reason"] = "two quadrics agree over a row node (exact)"
        return None, None, rec
    cdr = member_column_double_roots(mem)
    if cdr:
        rec["reason"] = f"column double roots: {len(cdr)}"
        rec["column_double_roots"] = cdr[:6]
        return None, None, rec
    pts = member_nodes(mem)
    sing = {p: singular_over_points_all_y(F, list(pts.values()), p) for p in primes}
    rec["singular_over_nodes_mod_p"] = sing
    rec["n_nodes"] = len(pts)
    if any(sing.values()):
        rec["reason"] = "singular over listed nodes modulo a prime"
        return None, None, rec
    return d, mem, rec


def member_record_16e(d, mem, reds, primes, seed, attempt, stats, t_start):
    J = H.to_json
    F = mem["F"]
    forms = {**mem["A"], **mem["B"]}
    surfaces = []
    for (name, a, bb, qk) in mem["surfaces"]:
        Pa, Pb, PQ = cofactors_16e(d, mem, a, bb, qk)
        chk = add(mul(forms[a], Pa), mul(forms[bb], Pb), mul(mem["quads"][qk], PQ))
        assert is_zero(sub(chk, F)), f"cofactor identity fails for {name}"
        surfaces.append({"name": name, "a": a, "b": bb, "q": qk, "cof": [J(Pa), J(Pb), J(PQ)]})
    th = mem["theta"]
    out = {"kind": "grid16e", "seed": seed, "attempt": attempt, "primes": list(primes),
           "profile": "grid16t (two complete rows on three quadrics and the column l_4 on Q inside the deg(D) = 3 determinantal family) whose three "
                      "row quadrics are E - t_1, E - t_2, e_rho E - t_3 with the scaled quadrics of the twelve-plane identity and the six b-planes as "
                      "columns, so that the two rows carry the six new columns c_1..c_6 on the fourth quadric E; plus the determinantal residual R "
                      "(uncoupled small-coefficient design, Wave 3h)",
           "degree_type": {"u": [2, 3, 3], "M": [[2, 2, 1], [1, 1, 0], [1, 1, 0]], "w": [4, 4, 3], "D": 3, "g": [2, 2, 3], "h": 3},
           "forms": {k: J(v) for k, v in forms.items()}, "quads": {k: J(v) for k, v in mem["quads"].items()},
           "roles": mem["roles"], "tau": mem["tau"], "erho": mem["erho"], "kappa_eff": mem["kappa_eff"], "match": mem["match"],
           "t": [J(x) for x in mem["t"]], "W": J(mem["W"]), "E": J(mem["E"]),
           "Q": J(d["Q"]), "L0": J(d["L0"]), "L1": J(d["L1"]), "beta": d["beta"], "c2": d["c2"], "alpha": d["alpha"],
           "l": [J(f) for f in d["l"]], "m": [J(f) for f in d["m"]], "M10": J(d["M"][1][0]), "M11": J(d["M"][1][1]), "M00": J(d["M"][0][0]),
           "u": [J(f) for f in d["u"]], "M": [[J(f) for f in r] for r in d["M"]], "w": [J(f) for f in d["w"]], "D": J(d["D"]),
           "theta": {k: (J(v) if isinstance(v, dict) else v) for k, v in th.items()}, "params": mem["params"],
           "cb": mem["cb"], "cq": mem["cq"], "K4": J(mem["K4"]),
           "g": [J(f) for f in mem["g"]], "h": J(mem["h"]), "v": [J(f) for f in mem["v"]], "F": J(F),
           "F_content": 1, "F_max_abs_coeff": max(abs(c) for c in F.values()), "F_monomials": len(F), "F_at_P5": F.get(P5, 0),
           "coefficient_profile": {"rows": [max(abs(c) for c in f.values()) for f in d["l"][:2]], "l3": max(abs(c) for c in d["l"][2].values()),
                                   "L1": max(abs(c) for c in d["L1"].values()), "E": max(abs(c) for c in mem["E"].values()),
                                   "M10_M11": [max(abs(c) for c in d["M"][1][0].values()), max(abs(c) for c in d["M"][1][1].values())]},
           "surfaces": surfaces, "n_surfaces": len(surfaces), "search_rejections": dict(stats),
           "reductions": {str(p): reds[p] for p in primes}, "even_vars": [5], "elapsed_s": round(time.time() - t_start, 1)}
    return out


def rebuild_16e(con):
    """rebuild the stored grid16e member from its parts (all identities asserted); returns (design, member)"""
    P = from_json_poly
    rl = con["roles"]
    pr = con["params"]
    ls = [P(f) for f in con["l"]]
    return build_16e(rl, ls[0], ls[1], ls[2], P(con["L1"]), P(con["E"]), P(con["M10"]), P(con["M11"]), pr["c2"], pr["alpha"], pr["cp"], pr["b"],
                     pr["mu0"], pr["mu1"], pr["erho"], con["tau"], pr["sgn"])


def build_from_recipe(rc):
    """rebuild a grid16e member from a stored recipe (the inputs of build_16e)"""
    P = from_json_poly
    return build_16e(rc["roles"], P(rc["l1"]), P(rc["l2"]), P(rc["l3"]), P(rc["L1"]), P(rc["E"]), P(rc["M10"]), P(rc["M11"]), rc["c2"], rc["alpha"], rc["cp"],
                     rc["b"], rc["mu0"], rc["mu1"], rc["erho"], rc["tau"], rc["sgn"])

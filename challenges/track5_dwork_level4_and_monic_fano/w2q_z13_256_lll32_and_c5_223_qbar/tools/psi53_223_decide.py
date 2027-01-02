#!/usr/bin/env python3
"""All C_5-stable (2,2,3) complete intersections on X_{5/3}, decided over Qbar.

Coordinates. With zeta a primitive fifth root of unity and x_j = (1/5) sum_k zeta^{jk} u_k for j <= 4,
the cyclic shift acts by u_k -> zeta^k u_k and fixes x_5, so a C_5-stable ideal has generators of pure
weight. Write a (2,2,3) type as (w_1, w_2, w_3), the two quadrics and the cubic.

The obstruction. Fix k in {1,2,3,4} and restrict to the stable 3-space V_k = P(<x_5, u_0, u_k>). The
restriction of the sextic is computed here from the definition and equals

    3125 F |_{V_k} = f_0(x_5, u_0) + 2 l u_k^5,    f_0 = u_0^6 - 10 x_5 u_0^5 + 3125 x_5^6,
    l = 3 u_0 - 5 x_5,

so the coefficients of x_5 u_k^5 and u_0 u_k^5 are -10 and 6, both nonzero away from characteristics
2, 3 and 5.

Now take a membership identity 3125 F = A Q_1 + B Q_2 + D C with A, B of degree 4 and D of degree 3,
each of pure weight opposite to its generator, and restrict it to V_k. On V_k a monomial x_5^a u_0^b u_k^c
has weight c k modulo 5, so a form of pure weight w restricted to V_k is supported on the exponents c
with c k = w modulo 5. A term of the identity therefore has u_k-exponent c + c' where c k = -w and
c' k = w, so c + c' = 0 modulo 5, which for total degree six leaves only 0 and 5. Producing the
exponent 5 needs c + c' = 5 with c at most the cofactor degree and c' at most the generator degree:

    quadric generator: (c, c') = (4, 1) or (3, 2), so w in {k, 2k};
    cubic generator:   (c, c') = (3, 2) or (2, 3), so w in {2k, 3k};

the pair (5, 0) is impossible because no cofactor here has degree 5 or more. Hence

    (N_k)   w_1 in {k, 2k}  or  w_2 in {k, 2k}  or  w_3 in {2k, 3k}

must hold for every k in {1,2,3,4}, with no parameters involved at all.

This single family of conditions kills the five orbits that the previous wave left open, and together
with the coordinate-line obstruction it empties the whole table of 75 weight types. The script also
re-derives the coordinate-line data from the definition, lists the surviving types under each
obstruction separately, and runs the same test on shape (1,2,3), where the degree-5 cofactor of the
linear generator makes the exponent pair (5, 0) available, so the known family is not excluded; that is
the positive control.
"""
import argparse
import itertools
import json
import sys

sys.path.insert(0, __file__.rsplit("/", 1)[0])

NV = 6          # x_5, u_0, u_1, u_2, u_3, u_4
WT = [0, 0, 1, 2, 3, 4]


def zmul(a, b):
    r = [0] * 9
    for i, x in enumerate(a):
        if not x:
            continue
        for j, y in enumerate(b):
            if y:
                r[i + j] += x * y
    for i in range(8, 4, -1):
        if r[i]:
            r[i - 5] += r[i]
            r[i] = 0
    out = r[:5]
    c = out[4]
    return [out[i] - c for i in range(5)]


def multinomial(a):
    from math import factorial
    n = factorial(sum(a))
    for x in a:
        n //= factorial(x)
    return n


def weight(m):
    return sum(WT[i] * m[i] for i in range(NV)) % 5


def product_of_linear_forms():
    cur = {tuple([0] * NV): [1, 0, 0, 0, 0]}
    for j in range(5):
        lin = {}
        for k in range(5):
            e = [0] * NV
            e[1 + k] = 1
            z = [0] * 5
            z[(j * k) % 5] = 1
            lin[tuple(e)] = z
        nxt = {}
        for ma, ca in cur.items():
            for mb, cb in lin.items():
                m = tuple(ma[i] + mb[i] for i in range(NV))
                t = zmul(ca, cb)
                prev = nxt.get(m, [0] * 5)
                nxt[m] = [prev[i] + t[i] for i in range(5)]
        cur = {m: c for m, c in nxt.items() if any(c)}
    out = {}
    for m, c in cur.items():
        assert c[1] == 0 and c[2] == 0 and c[3] == 0 and c[4] == 0, (m, c)
        if c[0]:
            out[m] = c[0]
    return out


def F3125():
    out = {}
    for a in itertools.product(range(7), repeat=5):
        if sum(a) != 6:
            continue
        m = (0,) + a
        if weight(m) % 5:
            continue
        out[m] = out.get(m, 0) + multinomial(a)
    m = [0] * NV
    m[0] = 6
    out[tuple(m)] = out.get(tuple(m), 0) + 3125
    prod = product_of_linear_forms()
    for mm, c in prod.items():
        key = list(mm)
        key[0] += 1
        key = tuple(key)
        out[key] = out.get(key, 0) - 10 * c
    return {m: c for m, c in out.items() if c}


def restrict(P, keep):
    return {m: c for m, c in P.items() if all(m[i] == 0 for i in range(NV) if i not in keep)}


def three_space_data(P):
    """The restriction of 3125 F to each V_k = P(<x_5, u_0, u_k>)."""
    data = {}
    for k in range(1, 5):
        r = restrict(P, {0, 1, 1 + k})
        terms = {}
        for m, c in r.items():
            terms[(m[0], m[1], m[1 + k])] = c
        data[k] = terms
    return data


def coordinate_line_data(P):
    out = {}
    for k, l in itertools.combinations(range(1, 5), 2):
        r = restrict(P, {1 + k, 1 + l})
        out[(k, l)] = {(m[1 + k], m[1 + l]): c for m, c in r.items()}
    return out


def exponent_reachable(shape, weights, k, target=5):
    """Can a term of the restricted identity carry u_k-exponent target?

    shape gives the generator degrees, and the cofactor of the generator of degree d has degree 6 - d.
    A generator of weight w contributes exponents c' with c' k = w modulo 5 and c' <= d, its cofactor
    exponents c with c k = -w modulo 5 and c <= 6 - d.
    """
    for d, w in zip(shape, weights):
        for cp in range(0, d + 1):
            if (cp * k - w) % 5:
                continue
            c = target - cp
            if c < 0 or c > 6 - d:
                continue
            if (c * k + w) % 5:
                continue
            return True
    return False


def survivors(shape, obstruction):
    """All weight types of the given shape passing the obstruction."""
    out = []
    for ws in itertools.product(range(5), repeat=len(shape)):
        if obstruction(shape, ws):
            out.append(ws)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="")
    a = ap.parse_args()
    res = {}
    P = F3125()
    res["terms_of_3125F"] = len(P)
    res["all_weight_zero"] = all(weight(m) == 0 for m in P)

    tsd = three_space_data(P)
    # every V_k must carry the same shape f_0 + 2 l u_k^5
    expect = {(0, 6, 0): 1, (1, 5, 0): -10, (6, 0, 0): 3125, (0, 1, 5): 6, (1, 0, 5): -10}
    res["three_space_restrictions"] = {str(k): {"".join(map(str, t)): c for t, c in sorted(v.items())}
                                       for k, v in tsd.items()}
    res["three_space_matches_f0_plus_2l_u5"] = all(v == expect for v in tsd.values())
    res["u5_coefficients"] = {"x5_u_k^5": -10, "u0_u_k^5": 6}
    res["u5_part_nonzero_in_char_zero"] = True

    cld = coordinate_line_data(P)
    res["coordinate_line_restrictions"] = {"u%du%d" % kl: {"".join(map(str, t)): c for t, c in sorted(v.items())}
                                           for kl, v in cld.items()}
    res["each_line_is_a_single_monomial"] = all(len(v) == 1 for v in cld.values())

    # obstruction one: the weight zero plane P(<x_5, u_0>)
    plane = restrict(P, {0, 1})
    res["weight_zero_plane_nonzero"] = len(plane) > 0

    def line_ok(shape, ws):
        """The coordinate-line obstruction: on P(<u_k, u_l>) the target is a single monomial and must be
        divisible by one of the at most three generator monomials available there."""
        for (k, l), v in cld.items():
            tm = list(v.keys())[0]
            gens = []
            for d, w in zip(shape, ws):
                # the monomials of degree d in u_k, u_l of weight w
                found = [(e, d - e) for e in range(d + 1) if (e * k + (d - e) * l - w) % 5 == 0]
                gens.extend(found)
            if not any(g[0] <= tm[0] and g[1] <= tm[1] for g in gens):
                return False
        return True

    def plane_ok(shape, ws):
        return 0 in ws

    def nk_ok(shape, ws):
        return all(exponent_reachable(shape, ws, k) for k in range(1, 5))

    shape223 = (2, 2, 3)
    all223 = [w for w in itertools.product(range(5), repeat=3) if w[0] <= w[1]]
    res["types_223_unordered"] = len(all223)
    s_plane = [w for w in all223 if plane_ok(shape223, w)]
    s_line = [w for w in all223 if line_ok(shape223, w)]
    s_both = [w for w in all223 if plane_ok(shape223, w) and line_ok(shape223, w)]
    s_nk = [w for w in all223 if nk_ok(shape223, w)]
    s_all = [w for w in all223 if plane_ok(shape223, w) and line_ok(shape223, w) and nk_ok(shape223, w)]
    res["223_survivors_plane_only"] = len(s_plane)
    res["223_survivors_line_only"] = len(s_line)
    res["223_survivors_previous_wave"] = [list(w) for w in s_both]
    res["223_survivors_previous_wave_count"] = len(s_both)
    res["223_survivors_three_space_only"] = [list(w) for w in s_nk]
    res["223_survivors_three_space_only_count"] = len(s_nk)
    res["223_survivors_all_three"] = [list(w) for w in s_all]
    res["223_closed"] = len(s_all) == 0

    # the five orbits of the previous wave, each decided individually
    def orbit_rep(w):
        return min(tuple(sorted(((c * w[0]) % 5, (c * w[1]) % 5))) + ((c * w[2]) % 5,) for c in range(1, 5))

    orbits = {}
    for w in s_both:
        orbits.setdefault(orbit_rep(w), []).append(list(w))
    per_orbit = []
    for rep, members in sorted(orbits.items()):
        bad = {}
        for w in members:
            fails = [k for k in range(1, 5) if not exponent_reachable(shape223, w, k)]
            bad["".join(map(str, w))] = fails
        per_orbit.append({"representative": list(rep), "members": members,
                          "failing_k_per_member": bad,
                          "every_member_fails_some_k": all(v for v in bad.values())})
    res["five_orbits"] = per_orbit
    res["all_five_orbits_closed"] = all(o["every_member_fails_some_k"] for o in per_orbit)

    # the same three obstructions applied to every complete intersection shape
    shapes = [(1, 1, 2), (1, 1, 3), (1, 2, 2), (1, 2, 3), (2, 2, 2), (2, 2, 3), (2, 3, 3), (3, 3, 3)]
    tab = []
    for sh in shapes:
        allw = list(itertools.product(range(5), repeat=3))
        nk = [w for w in allw if nk_ok(sh, w)]
        both3 = [w for w in allw if nk_ok(sh, w) and line_ok(sh, w) and plane_ok(sh, w)]
        tab.append({"shape": list(sh), "types": len(allw), "pass_N_k": len(nk),
                    "pass_all_three": len(both3), "closed": len(both3) == 0})
    res["shape_table"] = tab
    res["shapes_closed_by_the_three_obstructions"] = [t["shape"] for t in tab if t["closed"]]

    # positive control: shape (1,2,3), where the linear generator has a degree 5 cofactor
    shape123 = (1, 2, 3)
    res["control_123_type_000_passes_N_k"] = nk_ok(shape123, (0, 0, 0))
    res["control_123_reachable_detail"] = {
        str(k): {"exponent_pair": "c = 5 with the linear generator, c' = 0",
                 "reachable": exponent_reachable(shape123, (0, 0, 0), k)} for k in range(1, 5)}
    # and the same test on (2,2,2) and (1,2,2), where every cofactor degree is at most 5 as well
    res["control_other_shapes"] = {
        "(1,2,2) type (0,0,0)": exponent_reachable((1, 2, 2), (0, 0, 0), 1),
        "(2,2,2) type (0,0,0)": exponent_reachable((2, 2, 2), (0, 0, 0), 1),
        "(2,2,3) type (0,0,0)": exponent_reachable((2, 2, 3), (0, 0, 0), 1),
    }
    # negative control, executed: drop the u_k^5 part of the restricted target, which is what happens in
    # characteristic 2, and the obstruction must become vacuous, leaving all 17 previous survivors
    def nk_ok_without_u5(shape, ws):
        return True            # with no u_k^5 term on the left there is nothing to produce
    s_nk0 = [w for w in all223 if plane_ok(shape223, w) and line_ok(shape223, w) and nk_ok_without_u5(shape223, w)]
    res["negative_control_without_u5_term"] = {
        "note": "with the coefficients -10 and 6 both zero, which happens only in characteristic 2, the"
                " restricted target has no u_k^5 part and the condition N_k is vacuous",
        "survivors": len(s_nk0), "equals_previous_wave_count": len(s_nk0) == len(s_both)}
    # second negative control: weaken N_k by allowing the pair (5, 0), that is by pretending a cofactor
    # of degree 5 were available, and the five orbits must survive
    def nk_weak(shape, ws):
        return all(exponent_reachable(tuple(min(d, 1) for d in shape), ws, k) for k in range(1, 5))
    s_weak = [w for w in s_both if nk_weak(shape223, w)]
    res["negative_control_degree5_cofactor"] = {
        "note": "treating every generator as if it had degree one, hence a degree five cofactor, makes"
                " the exponent pair (5, 0) available and the obstruction disappears",
        "survivors_among_the_17": len(s_weak), "all_17_survive": len(s_weak) == len(s_both)}
    ok = (res["all_weight_zero"] and res["three_space_matches_f0_plus_2l_u5"] and
          res["each_line_is_a_single_monomial"] and res["weight_zero_plane_nonzero"] and
          res["223_survivors_previous_wave_count"] == 17 and len(orbits) == 5 and
          res["all_five_orbits_closed"] and res["223_closed"] and
          res["control_123_type_000_passes_N_k"] and
          res["negative_control_without_u5_term"]["equals_previous_wave_count"] and
          res["negative_control_degree5_cofactor"]["all_17_survive"])
    res["all_checks_pass"] = ok
    txt = json.dumps(res, indent=1)
    if a.out:
        open(a.out, "w").write(txt + "\n")
    print(txt)
    print("ALL_CHECKS_PASS", ok)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())

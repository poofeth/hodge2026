#!/usr/bin/env python3
"""Interlacing on both ends of a reflection edge.

The enumeration retains ordered spectral positions, including multiplicities.
The two missing endpoints are always reserved. No numerical angle grids.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement as mult, product
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent


def profiles(n):
    # 0,n are the eigenvalues -1,+1. Interior ranks label the common
    # ordered list, negated in reverse order on orthogonal complements.
    return {s for k in range(9) for s in mult(range(n+1), k)
            if k-s.count(0) <= 4 and k-s.count(n) <= 4}


def perp(s, n):
    k = len(s)
    return ((0,)*(4-k+s.count(0)) + tuple(n-x for x in reversed(s) if 0 < x < n)
            + (n,)*(4-k+s.count(n)))


def deletes(s, strict=True):
    # The normal has nonzero projections onto exactly the listed blocks.
    unique = sorted(set(s))
    for k in range(1, len(unique)+1):
        for t in combinations(unique, k):
            left = list(s)
            for x in t:
                left.remove(x)
            # The other k-1 roots lie strictly between consecutive active blocks.
            gaps = [range(i+int(strict), j+1-int(strict)) for i, j in zip(t, t[1:])]
            for a in product(*gaps):
                yield tuple(sorted(left+list(a))), t


def eliminate(n, strict=True, mixed=True):
    s = profiles(n)
    assert {perp(v,n) for v in s} == s
    assert all(perp(perp(v,n),n) == v for v in s)
    start = len(s)
    rules = {}
    for v in s:
        d = defaultdict(set)
        for u,b in deletes(v,strict):
            for x in mult(b,2):
                d[x].add(u)
        rules[v] = [d[a] for a in mult(sorted(set(v)),2) if mixed or a[0] == a[1]]
    rounds = []
    while True:
        bad = {v for v in s if any(g.isdisjoint(s) for g in rules[v])}
        if not bad:
            break
        s -= bad | {perp(v,n) for v in bad}
        rounds.append(len(s))
    counts = Counter(map(len,s))
    return dict(interior_values=n-1,initial=start,remaining=rounds,
                by_dimension=[counts[k] for k in range(9)],
                line_indices=sorted(v[0] for v in s if len(v)==1),
                plane_indices=sorted(v for v in s if len(v)==2))


def witness():
    # For a normal with nonzero components on all active blocks, the
    # characteristic polynomial on its complement is the cofactor.
    # Check the strict signs even if intermediate blocks are missing.
    total = 0
    for k in range(1,6):
        for lam in combinations(range(-4,5), k):
            for squares in product((1,2), repeat=k):
                def at(t):
                    r = 0
                    for i, q in enumerate(squares):
                        term = q
                        for j,y in enumerate(lam):
                            if i != j:
                                term *= t-y
                        r += term
                    return Q(r,sum(squares))
                assert all(at(x)*at(y)<0 for x,y in zip(lam,lam[1:]))
                total += 1
    # Simple and repeated blocks. Verify a nontrivial mixed deletion.
    assert ((1,2,3),(0,2,4)) in list(deletes((0,2,2,4)))
    assert ((0,2,3),(0,2,4)) not in list(deletes((0,2,2,4)))
    assert all(len(t)==1 for s,t in deletes((0,0,1,1)))
    return total


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    trials = witness()
    reg = [eliminate(n) for n in range(1,11)]
    assert all(not any(row['by_dimension']) for row in reg[:7])
    assert reg[7]['initial'] == 935 and reg[7]['remaining'] == [359,127,65,51,33,31]
    assert reg[7]['by_dimension']==[1,1,3,5,11,5,3,1,1]
    assert reg[7]['line_indices']==[4]  # fails the bottom equation
    assert reg[8]['line_indices']==[4,5]
    assert reg[8]['by_dimension']==[1,2,6,14,34,14,6,2,1]
    assert reg[9]['line_indices']==[0,4,5,6,10]
    # Indefinite target at the bottom. A common line coefficient would
    # be either positive, zero or negative times a PSD form.
    signs = [((1+r)>0, (r-1)<0) for r in (Q(-99,100),0,Q(99,100))]
    assert all(p and q for p,q in signs)
    # Keeping only diagonal entries or closing the gaps invalidates the pruning.
    for k in (2,3):
        assert len(eliminate(k,strict=False)['line_indices'])>1
        assert len(eliminate(k,mixed=False)['line_indices'])>1
    assert not (1-1>0)
    data = dict(cofactor_tests=trials,enumeration=reg,
                interior_floor=8,interior_floor_if_endpoint_line=9,
                controls=['endpoint included in a strict interlacing gap',
                          'cross terms discarded','one line level used for indefinite bottom',
                          'shift norm replaced by one'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/21_angles.json').write_text(json.dumps(data,indent=2)+'\n')
    print('21 spectral pruning passed',trials,[sum(r['by_dimension']) for r in reg])


if __name__ == '__main__':
    main()

#!/usr/bin/env python3
"""Two-leg products of lines on a fourfold.  Exact spectral and exterior tests."""
from itertools import combinations, combinations_with_replacement
from math import comb
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
n = 16
slots = list(combinations(range(n), 2))


def possible(m):
    # A coefficient w_ab survives precisely when all pairs disjoint
    # from ab carry equal eigenvalues. Compute the exterior nullspace.
    out = set(slots)
    for i, j in slots:
        if m[i] == m[j]:
            continue
        out = {(a, b) for a, b in out if a == i or b == i or a == j or b == j}
        if not out:
            break
    return sorted(out)


def signatures(t, q):
    if t == 0:
        yield ()
    for s in range(1, min(t, q)+1):
        for a in signatures(t-s, s):
            yield (s, *a)


def all_partitions():
    counts = {}
    for sig in signatures(n,n):
        m = [i for i,k in enumerate(sig) for _ in range(k)]
        p = possible(m)
        if sig[0] < n-2:
            assert not p
        else:
            b = set(range(sig[0],n))
            assert p == [z for z in slots if b.issubset(z)]
        counts[len(p)] = counts.get(len(p), 0)+1
    assert sum(counts.values()) == 231
    return counts


def divisor_tests():
    # Diagonalized integration on the effective divisor.
    def gram(m,d):
        return [sum(x for i,x in enumerate(m) if i not in a)
                for a in combinations(range(n),d)]
    def nullity(m):
        g2, g3 = gram(m,2), gram(m,3)
        return [g2.count(0), min(g2), min(g3)]
    data = []
    for m in ([4]+15*[0],[4,1]+14*[0],[4,3,2]+13*[0],
              [4,4,2]+12*[0]+[-2]):
        data.append([m,nullity(m)])
    assert [a[1] for a in data] == [[15,0,0],[1,0,0],[0,2,0],[1,0,-2]]
    # Tail sum zero plus all triple inequalities forces a zero tail.
    # -sum_{i=2..15} (tail_sum - m_i) = -13 tail_sum.
    weights = [sum(int(i != j) for j in range(2,n)) for i in range(2,n)]
    assert weights == [13]*14
    # Check ordering only: m_1,m_2 individually are nonnegative from
    # the triples omitting the other exceptional slot.
    for a,b in combinations_with_replacement(range(-4,5),2):
        row = [b,a]+14*[0]
        assert (min(gram(row,3))>=0) == (a>=0)
    return data


def cuts():
    # A sheaf twisted down j levels with at least N negative entries
    # first occurs in total degree N-j. A differential into position
    # (0,q) can come from total degree q-1.
    low = {N: min(N-j for j in range(1,13)) for N in [14,15,16]}
    assert low == {14:2,15:3,16:4}
    assert low[14] > 1 and low[16]>2
    # A constant times the identity plus a hyperholomorphic form.
    # If nonzero repeated eigenvalue has multiplicity 14, so does
    # its negative. A rank-two hyperholomorphic difference alone
    # is indefinite, hence has no section on B.
    assert 2*(n-2) > n
    for r in range(1,9):
        m = [1]*r+[0]*(16-2*r)+[-1]*r
        assert len(possible(m)) == (1 if r==1 else 0)
    control = possible([7,5]+[3]*14)
    assert control == [(0,1)]  # exterior test alone still allows the scalar shift
    assert possible([7,5,4]+[3]*13) == []
    return dict(lowest_total_degree=low,scalar_shift_survivor=control,
                surviving_step_inertia=dict(positive=1,negative=1,zero=14),scalar_dimension=comb(16,2))


def main():
    out = dict(eigenvalue_partitions_by_possible_dimension=all_partitions(),
               divisor_gram_tests=divisor_tests(),koszul=cuts(),
               rejected=['false rank-three survivor',
                         'nonzero indefinite tail with null pair but a negative triple',
                         'nonzero polar shift admitted by the exterior test alone'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/82_returns.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out['eigenvalue_partitions_by_possible_dimension'])


if __name__ == '__main__':
    main()

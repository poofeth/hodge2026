#!/usr/bin/env python3
"""The two cohomology ends of the interleaved fourfold presentation."""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent


def list_terms(s):
    p=4+s;q=2*p-5;w=p+31+s
    def difference(z,v):
        return z+[(n-v,-a) for n,a in z]
    unknown=[(0,-s)]
    z=[(0,-s)]
    for v in (1,2,4,8,16):z=difference(z,v)
    unknown.extend(z[1:])
    # Start with 5, add the 5-fold Koszul differences one at a time.
    terms={0:5}
    for j in range(1,q+1):
        b=(2*w+1)*(15*q+j)
        y=[(j,1),(0,-1)] if j<=p else [(0,1),(-31-j+p,-1)]
        for v in (1,2,4,8):y=difference(y,v*b)
        for n,c in y:terms[n]=terms.get(n,0)+c
    assert not terms.pop(0)
    assert all(abs(c)==1 for c in terms.values())
    assert not set(terms).intersection(n for n,_ in unknown)
    out=sorted(list(terms.items())+unknown,reverse=True)
    assert [sum(c*(n**j) for n,c in out) for j in range(5)]==[5,0,0,0,0]
    return out


def ends(s):
    p=4+s;q=2*p-5;w=p+31+s
    off=q if q==p else 31+q-p
    last=15*(2*w+1)*16*q+(off if q>p else 0)
    assert off>=5
    return p,last,off


def sections(n,t):
    assert n>12*t
    return sum((-1)**j*comb(12,j)*(n-j*t)**16 for j in range(13))


def test(s):
    rows=list_terms(s)
    p,l,off=ends(s)
    assert rows[:2]==[(p,1),(p-1,1)]
    assert rows[-2:]==[(-l+off,1),(-l,-1)]
    assert min(n for n,c in rows if c>0)==-l+off
    assert l-off>p+31
    # Work in multiples of the principal polarization.
    t=3;a=48
    b=sections(a,t)
    assert b>1
    def top(k):
        assert k>0
        return sum(c*(1 if a*n==k else sections(a*n-k,t)) for n,c in rows if c>0 and a*n>=k)
    def bottom(n):
        assert n>(l-off)*a
        return sum(-c*(1 if -a*k==n else sections(-a*k-n,t)) for k,c in rows if c<0 and -a*k>=n)
    # A mismatch of end positions, regardless of flat type, is impossible:
    # choose the flat twist making the last degree-zero term trivial.
    shift=(l-p)*a
    assert top(p*a)==bottom(p*a+shift)==1
    assert top(p*a+1)==bottom(p*a+shift+1)==0
    assert top((p-1)*a)==b+1 and bottom((p-1)*a+shift)==b
    # The rank-three modification compares H^1 of the dual with H^2
    # of the original beyond the entire upper support.
    assert bottom(l*a)==1 and l>p
    for m in (1,shift//2,shift-1,shift+1,2*shift):
        k=max(p*a,l*a-m)
        assert (top(k),bottom(k+m)) in [(0,1),(1,0)]
    # Erasing the second positive row would miss the one-section mismatch.
    bad=[r for r in rows if r[0]!=p-1]
    assert sum(c for n,c in bad if n==p-1)==0
    assert sum(c for _,c in bad)!=5 and b==bottom((p-1)*a+shift)
    return dict(s=s,positive=p,last_source=l,gap=off,
                forced_m_over_a=l-p,rank_two_discrepancy=1,rank_three_discrepancy=1)


def all_ranks():
    count=0
    for s in [*range(1,129),10**3,10**5,10**9]:
        p,l,off=ends(s)
        assert l-off>p+31 and off>=5 and 2*(p+31+s)+1>2*off
        count+=1
    return count


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    examples=[test(s) for s in (1,2,3,4,17,48,128)]
    b=sections(48,3)
    out=dict(expanded=examples,symbolic_samples=all_ranks(),sample_sections=[b+1,b],
             nonaligned_faults=len(examples)*5,missing_row_controls=len(examples))
    path=HERE/'receipts/132_divisor_test.json'
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(out,indent=2)+'\n')
    print('132 passed',out['expanded'][4],out['sample_sections'])

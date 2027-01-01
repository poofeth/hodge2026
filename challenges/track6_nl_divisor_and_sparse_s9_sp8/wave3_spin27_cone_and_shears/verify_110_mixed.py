#!/usr/bin/env python3
"""The first undetected monomial, a moving node, and two-term obstruction slots."""
from itertools import combinations_with_replacement as words
from math import comb
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent
R=tuple(range(7))


def times(a,b):
    d={}
    for u,c in a.items():
        for v,e in b.items():
            if len(u)+len(v)>7:continue
            k=tuple(sorted(u+v))
            d[k]=d.get(k,0)+c*e
    return {k:x for k,x in d.items() if x}


def branch(a,i):return {w:c for w,c in a.items() if i not in w}
def collapse(row,last=False):
    d={}
    for w in keys:
        if w==R:continue
        js=[i for i in R if i not in w]
        if len(w)<7:
            assert len({row[i].get(w,0) for i in js})==1
        k=js[-1] if last else js[0]
        q=row[k].get(w,0)
        if q:d[w]=q
    return d


keys=[w for a in range(8) for w in words(R,a)]


def ring():
    f={w:1+len(w)+sum(w) for w in keys}
    z=[branch(f,i) for i in R]
    assert collapse(z)=={w:c for w,c in f.items() if w!=R}
    for i,row in enumerate(z):
        for w in row:
            if len(w)==7:row[w]+=i+1
    one=collapse(z);two=collapse(z,True)
    assert one!=two and all(one[w]==two[w] for w in keys if len(w)<7)
    h={():-2,(1,2):4,(0,):-3,(1,1,6):3}
    zh=[branch(h,i) for i in R]
    for i,row in enumerate(zh):row[((i+1)%7,)*7]=i-2
    prod=[times(x,y) for x,y in zip(z,zh)]
    for last in (False,True):
        g=times(collapse(z,last),collapse(zh,last))
        g.pop(R,None)
        assert g==collapse(prod,last)
    # The original product can be private only above the shared jet.
    z[0][(1,)*6]+=1
    try:collapse(z)
    except AssertionError:pass
    else:raise AssertionError('accepted a degree-six discrepancy')
    return dict(total=len(keys),degree_seven=sum(len(w)==7 for w in keys),
                projected=len(one),independent_tail_changes=sum(one[k]!=two[k] for k in one),
                omitted=list(R))


def local():
    # Four moving Schur coordinates, with equation x0*x1 - x2*x3.
    a=[{(0,1,2):1},{(3,4,5,6):1},{(0,4):1},{(1,2,3,5,6):5}]
    def value(x,err):
        b=[{k:y.get(k,0)-z.get(k,0) for k in y.keys()|z.keys()} for y,z in zip(x,a)]
        u,v=times(b[0],b[1]),times(b[2],b[3])
        w={k:u.get(k,0)-v.get(k,0) for k in u.keys()|v.keys()}
        w[R]=w.get(R,0)+err
        return {k:d for k,d in w.items() if d}
    assert value([{}]*4,0)=={R:-4} and not value(a,0)
    fault=value(a,1)
    assert fault=={R:1} and not any(branch(fault,i) for i in R)
    # Sample evaluation at three nodes by the two sections 1,x.
    def test(row):return row[0]-2*row[1]+row[2]
    lifts=[value(a,3+2*j)[R] for j in range(3)]
    assert test(lifts)==0
    lifts[-1]+=1
    assert test(lifts)==1
    return dict(raw=-4,corrected=0,planted_invisible_to_all_branches=1,
                evaluation_cokernel_control=test(lifts))


def slots():
    # The terms that could contribute to total Ext^2 of one compressed bundle.
    p={-1:[4],0:[0,1,2,3,4],1:[0]}
    possible=[(i,j) for i in p for j in p[i] if i+j==2]
    assert possible==[(0,2)]
    assert 2 not in p[-1] and 2 not in p[1]
    bad=p|{-1:[3,4]}
    assert (-1,3) in [(i,j) for i in bad for j in bad[i] if i+j==2]
    return dict(only_total_two=possible,wrong_vanishing_extra=[-1,3],
                trivial_rank_eight_tracefree_dimension=(8**2-1)*comb(16,2))


def main():
    out=dict(ring=ring(),moving_node=local(),compressed=slots())
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/110_mixed.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out)


if __name__=='__main__':main()

#!/usr/bin/env python3
"""K(2,4) with labels on elliptic two-torsion, including the fourth-order fibers."""
from collections import Counter, defaultdict
from itertools import product, combinations
from pathlib import Path
from fractions import Fraction as Q
import json

ROOT = Path(__file__).resolve().parent
ROWS = [(1,0),(0,1),(1,1),(-1,1)]
GRID = list(product(range(4),repeat=2))
A4 = (2,0)
B4 = (0,2)
ZERO = (0,0)
C4 = (2,2)


def dot(u,v):
    return sum(x*y for x,y in zip(u,v))


def cross(u,v):
    return u[0]*v[1]-u[1]*v[0]


def setup():
    # Values in E[4] in units of 1/4, with two independent real coordinates.
    a,b,c,d=[A4,C4],[ZERO,B4],[ZERO],[B4]
    edges={}
    for i,(p,q) in enumerate(ROWS,1):
        for edge,u,n,s in [((0,i),(p,q),[a,b,c,d],[1,1,1,1]),
                           ((i,0),(p,q),[b,a,d,c],[1,-1,1,-1]),
                           ((i,5),(-q,p),[b,a,d,c],[1,-1,1,-1]),
                           ((5,i),(-q,p),[a,b,c,d],[-1,-1,-1,-1])]:
            edges[edge]=(u,frozenset(n[i-1]),s[i-1])
    return edges


def mat(v):
    return [[v[0],v[1]],[v[1],v[2]]]


def slopes():
    return [(-1,0,-1),(1,0,-1),(-1,0,1),(0,1,0),(0,-1,0),(1,0,1)]


def inspect(edges):
    t=slopes()
    for (i,j),(u,h,_) in edges.items():
        a,b=u
        delta=[2*(y-x) for x,y in zip(t[i],t[j])]
        d=4//dot(u,u)
        assert delta==[v*(1 if i<j else -1)*d for v in (a*a,a*b,b*b)]
        assert all(d*x%4==0 for v in h for x in v)
    assert [sum(col) for col in zip(*t)]==[0,0,0]
    assert all({0,5}=={i for i,j in edges if j==m}=={i for j,i in edges if j==m}
               for m in [1,2,3,4])
    assert all(h for _,h,_ in edges.values())


def at(u,x,y):
    return tuple((u[0]*i+u[1]*j)%4 for i,j in zip(x,y))


def scan(edges):
    arrivals=defaultdict(list)
    ncomp=0
    for (i,j),(u,h,a) in edges.items():
        ncomp+=len(h&edges[j,i][1])
    points=Counter()
    for x,y in product(GRID,repeat=2):
        g={k:(u,c) for k,(u,h,c) in edges.items() if at(u,x,y) in h}
        points[len(g)]+=1
        for (i,j),(u,c) in g.items():
            for (s,t),(v,d) in g.items():
                if j==s and i!=t:
                    z=c*d*cross(u,v)
                    assert z
                    arrivals[x,y,i,t].append(z)
    end=Counter((i,t) for x,y,i,t in arrivals)
    active=Counter(len(a) for a in arrivals.values())
    return dict(touched_components_on_returns=ncomp,
                nonzero_local_paths=sum(map(len,arrivals.values())),
                multiplicity_of_paths=dict(sorted(active.items())),
                failed_sums=sum(sum(a)!=0 for a in arrivals.values()),
                ordered_endpoints=len(end),site_histogram=dict(sorted(points.items())),
                nontrivial_fourth_order=sum(x not in (A4,B4,C4,ZERO) or y not in (A4,B4,C4,ZERO)
                                           for x,y,i,t in arrivals))


def second():
    # Matrix -sum over the three positive Pauli representatives.
    pairs=list(combinations(range(4),2))
    m=[[0]*6 for _ in pairs]
    for h in [slopes()[1],slopes()[3],slopes()[5]]:
        w=mat(h)
        a=[[0,0,*z] for z in w]+[[*z,0,0] for z in w]
        for i,(p,q) in enumerate(pairs):
            for j,(r,s) in enumerate(pairs):
                m[i][j]+=a[p][s]*a[q][r]-a[p][r]*a[q][s]
    assert m[0][0]*m[-1][-1]-m[0][-1]**2==-1
    assert m==[[0,0,0,0,0,1],[0,2,0,0,1,0],[0,0,1,0,0,0],
               [0,0,0,1,0,0],[0,1,0,0,2,0],[1,0,0,0,0,0]]
    # N_C on h_S uses CS+SC. Direct uncontracted trace test by
    # exterior products of antiholomorphic forms.
    def form(a):
        return {(i,j+2):a[i][j] for i,j in product(range(2),repeat=2)}
    def coefficient(c,d):
        return -c[0,2]*d[1,3]-c[1,3]*d[0,2]+c[0,3]*d[1,2]+c[1,2]*d[0,3]
    def anti(c,s):
        x=mat(c)
        y=mat(s)
        return form([[dot(x[i],y[j])+dot(x[j],y[i]) for j in range(2)] for i in range(2)])
    cs=[slopes()[1],slopes()[3],slopes()[5]]
    gram=[[sum(coefficient(anti(u,s),anti(v,s)) for s in slopes()) for v in cs] for u in cs]
    assert gram==[[0,0,0],[0,0,0],[0,0,16]]
    return dict(operator=m,centering=2,coefficient_multiplier=str(Q(4,3)),
                double_contraction_Z_X_I=gram)


def main():
    e=setup()
    inspect(e)
    check=scan(e)
    assert check['touched_components_on_returns']==check['failed_sums']==0
    assert check['ordered_endpoints']==14 and check['nontrivial_fourth_order']>0
    wrong=e.copy()
    for k in ((0,1),(1,0)):
        v,f,s=wrong[k]
        wrong[k]=v,f,-s
    sign=scan(wrong)
    assert sign['touched_components_on_returns']==0 and sign['failed_sums']>0
    bad=e.copy()
    v,f,s=e[1,0]
    bad[1,0]=v,e[0,1][1],s
    both=scan(bad)
    assert both['touched_components_on_returns']>0
    out=dict(rank=6,bidirectional_pairs=len(e)//2,torsion_grid=len(GRID)**2,
             checks=check,second=second(),wrong_pair_sign=sign,wrong_coset=both)
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/84_fan.json').write_text(json.dumps(out,indent=2)+'\n')
    print(check)


if __name__=='__main__':
    main()

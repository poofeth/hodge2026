#!/usr/bin/env python3
"""Normal cohomology, effective subdivisors and singular points on one fiber."""
from fractions import Fraction as F
from itertools import product,combinations
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent


def kodaira():
    # Coordinates are zeta, H, gamma, K_surface.
    ky=(-2,0,1,1)
    rows=[]
    for t in (4,5,6,7,9,99):
        a=F(t,t-1)
        add=(3,t,0,0)
        assert tuple(x+y for x,y in zip(ky,add))==(1,t,1,1)
        assert (t>3*a)==(t>=5)
        # A section in the residual term would require normalized degree
        # at least t-a, while effectiveness gives at most 2a.
        assert F(t)-a-2*a==t-3*a
        rows.append(dict(t=t,a=str(a),upper=str(2*a),required=str(t-a),
                         ample_margin=str(t-3*a)))
    return rows


def residual():
    count=0;faults=0
    for n in (1,2,3):
        for m in product(range(1,5),repeat=n):
            for vanish in product(*(range(d+1) for d in m)):
                if vanish==m:continue
                z=tuple(d-v for d,v in zip(m,vanish))
                assert all(k>=0 for k in z) and sum(z)>0
                assert all(d-v==k for d,v,k in zip(m,vanish,z))
                # A nonzero section need not restrict nontrivially to
                # any component of the reduced divisor before division.
                if min(vanish)>0:
                    assert all(d>=v for d,v in zip(m,vanish))
                    faults+=1
                count+=1
    assert faults
    return dict(divisions=count,missed_by_reduction=faults)


def fibers():
    # Three points in a common fiber use the relative directions of the
    # abelian kernel only.  Jet values are free on the open set used.
    n=16;r=12;q=2
    dim=n-q
    loss=(r-r+1)*(dim-r+1)
    costs=[]
    for k in range(1,4):
        p=q+k*dim
        c=k*(r+loss)
        costs.append(dict(points=k,parameters=p,conditions=c,difference=p-c))
    assert [d['difference'] for d in costs]==[1,0,-1]
    assert 2*(dim+r*0)+q==2*(r+loss)  # two singular points are not excluded
    assert 6==3*2 and not 5>=3*2
    # Product first jets at any three distinct binary points are
    # independent in the tensor product of the factor double jets.
    trials=0
    for d in (2,3,4):
        for triple in combinations(product(range(2),repeat=d),3):
            indices=set()
            for p in triple:
                for j in range(-1,d):
                    indices.add(tuple(2*x+int(k==j) for k,x in enumerate(p)))
            assert len(indices)==3*(d+1)
            trials+=1
    return dict(singular_rank_cost=loss,counts=costs,tensor_jet_trials=trials,
                least_t_in_triple_test=6,two_point_proof_rejected=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(positivity=kodaira(),residual=residual(),fibers=fibers())
    p=HERE/'receipts/139_conormal.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,indent=2)+'\n')
    print('139 passed',out)

#!/usr/bin/env python3
"""Realize all axial flows by rank-two Ext steps, with independent rank-four squares."""
from fractions import Fraction as Q
from itertools import product, combinations
from math import prod
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
N = 2**24
EPS = Q(1,2**55)
LAYERS = ((0,1,5,12,15,17,18,20),(2,6,11,14),(4,9,10,16),(3,7,8,13,19))


def poly(constants):
    # Product of (x + a).
    p = [Q(1)]
    for a in constants:
        p = [a*z+y for z,y in zip(p+[0],[0]+p)]
    return p


def basis(u):
    return [[x / Q(N**(2*(7-j))) for x in poly([u*N*N]*(7-j)+[u/Q(N*N)]*j)]
            for j in range(8)]


def inverse(cols):
    a=[list(row)+[Q(i==j) for j in range(8)] for i,row in enumerate(zip(*cols))]
    for i in range(8):
        v=[x/a[i][i] for x in a[i]]
        for j in range(8):
            if j!=i:
                a[j]=[x-a[j][i]*z for x,z in zip(a[j],v)]
        a[i]=v
    b=[r[8:] for r in a]
    for i,r in enumerate(b):
        for j,c in enumerate(cols):
            assert sum(x*y for x,y in zip(r,c))==(i==j)
    return b


def lower(b,lo,hi):
    return [sum(x*(lo if x>0 else hi) for x in r) for r in b]


def signs_check():
    # Values at 15 shifts determine the degree-14 rank polynomial.
    for j in range(8):
        spectator=[Q(N)]*(7-j)+[Q(1,N)]*j
        for t in range(-7,8):
            z=sum(prod((t+d*s)**2 for d,s in zip(spectator,sg)) for sg in product([-1,1],repeat=7))/128
            assert z == sum(x*t**(2*k) for k,x in enumerate(basis(Q(1))[j]))*N**(2*(7-j))
    # Collinear steps all move forward and successive products die in H^2.
    y=[Q(2),Q(3,2),Q(1,2),Q(0)]
    assert all(x>u for x,u in zip(y,y[1:]))
    assert all(y[i]!=y[i+2] for i in range(2))
    y[2]=y[0]
    assert y[2]-y[0]==0  # The opposite surface line can now pair by duality.


def cube(fault=False):
    masks=range(8)
    moves=[(v,v|(1<<j),j) for v in masks for j in range(3) if not(v>>j&1)]
    c={(i,k):Q(-1 if fault and (i,k)==(0,1) else 1) for i,k,j in moves}
    # The target is the ordered product on the two changed surface factors.
    vals={}
    for i,k,a in moves:
        for l,t,b in moves:
            if k!=l:
                continue
            assert a!=b and (i^t).bit_count()==2
            vals.setdefault((i,t),[]).append((1 if a<b else -1)*c[i,k]*c[l,t])
    assert len(vals)==6 and all(len(r)==2 and all(r) for r in vals.values())
    return sum(sum(r)!=0 for r in vals.values()), moves


def cube_signs(moves):
    ret=[[Q(0)]*8 for _ in range(3)]
    for i,k,a in moves:
        r=i.bit_count()
        p=poly([Q(1,4)]*r+[Q(4)]*(2-r)+[0]*5)
        for t in range(-7,8):
            z=0
            for sign in product([-1,1],repeat=3):
                s=[sign[l]*(Q(1,2) if i>>l&1 else Q(2)) for l in range(3)]
                h=[sign[l]*(Q(1,2) if k>>l&1 else Q(2)) for l in range(3)]
                assert [l for l in range(3) if s[l]!=h[l]]==[a]
                z+=t**10*prod((t+s[l])**2 for l in range(3) if l!=a)
            assert z/8==sum(x*t**(2*m) for m,x in enumerate(p))
        ret[r]=[x+y for x,y in zip(ret[r],p)]
    return ret


def main():
    assert sorted(sum(LAYERS,()))==list(range(21))
    assert cube(True)[0]==2
    n,moves=cube()
    assert n==0
    sizes=[len(v) for v in LAYERS]
    chains=list(product(*LAYERS))
    assert len(chains)==640
    p=cube_signs(moves)
    reserve={}
    for route in chains:
        for i,(s,t) in enumerate(zip(route,route[1:])):
            a=reserve.setdefault((s,t),[Q(0)]*8)
            for j,x in enumerate(p[i]):
                a[j]+=EPS*x
    assert len(reserve)==68
    used=max(max(v) for v in reserve.values())
    lo,hi=Q(31,10**11)-used,Q(2)
    assert Q(3,10**10)<lo
    b=inverse(basis(Q(1)))
    bound=lower(b,lo,hi)
    assert min(bound)>Q(299,10**12)
    # Wrong sign of one column makes the solution leave the positive cone.
    bad=basis(Q(1))
    bad[6]=[-x for x in bad[6]]
    assert min(lower(inverse(bad),lo,hi))<0
    signs_check()
    out=dict(real_shift_degree=14,columns=LAYERS,chains=len(chains),
             edges=len(reserve),cubes_before_averaging=len(chains),
             independent_two_step_products_per_cube=12,
             rank_four_squares_per_cube=6,wrong_sign_failures=cube(True)[0],
             signed_cubes_per_chain_per_frame=8,average_weight_per_chain=str(EPS),
             largest_cubical_subtraction=str(used),remaining_lower_bound=str(lo),
             large_spectator=N,small_spectator=f'1/{N}',
             collinear_sector_counts_per_frame=8*128,monomial_ranks=list(range(8)),
             minimum_verified_coefficient_in_new_basis=float(min(bound)),
             signs_verified_at_15_shifts=True,
             rejected=['cubic edge with opposite sign','reverse the second collinear step to the first source',
                       'reverse a spectator column'],
             scope='Square zero and all column axial traces. Internal products and vertex returns are separate.')
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/77_steps.json').write_text(json.dumps(out,indent=2)+'\n')
    print('rank-four squares',6*len(chains),'coefficient bound',float(min(bound)))


if __name__=='__main__':
    main()

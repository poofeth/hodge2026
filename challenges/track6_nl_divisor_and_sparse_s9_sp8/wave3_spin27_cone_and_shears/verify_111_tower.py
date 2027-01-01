#!/usr/bin/env python3
"""Checks for the two centers, the first mixed monomial and the limit weights."""
import json
from itertools import combinations_with_replacement as cwr
from math import comb, prod
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def mul(x, y, cutoff):
    ans = {}
    for a, u in x.items():
        for b, v in y.items():
            if len(a)+len(b)<cutoff:
                c = tuple(sorted(a+b))
                ans[c] = ans.get(c, 0)+u*v
    return {a:u for a,u in ans.items() if u}


def trunc(x, k, omit=None):
    return {a:u for a,u in x.items() if len(a)<k and omit not in a}


def ring_element(x, p, q):
    return [trunc(x, p, i) for i in range(7)]+[trunc(x, q)]


def valid(t, p, q):
    assert len(t)==8
    assert all(trunc(t[i],p,i)==t[i] for i in range(7))
    assert trunc(t[-1],q)==t[-1]
    assert all(trunc(t[-1],q,i)==trunc(t[i],q) for i in range(7))
    return True


def multiply(t, u, p, q):
    valid(t,p,q)
    valid(u,p,q)
    out=[mul(a,b,p if i<7 else q) for i,(a,b) in enumerate(zip(t,u))]
    valid(out,p,q)
    return out


def rejected(f):
    try:
        f()
    except AssertionError:
        return True
    raise AssertionError("fault survived")


def dim(d,k):
    return comb(d+k-1,d)


def restrict(t, p, q):
    out=[trunc(z,p) for z in t[:-1]]+[trunc(t[-1],q)]
    valid(out,p,q)
    return out


def spaces():
    # S_7/J_7^2 has a full order-six jet and seven order-13 jets.
    p,q=14,7
    low=dim(7,q)
    common=tuple(range(7))
    x=ring_element({():2,(0,):3,(1,2):1,(5,)*6:-1,common:7},p,q)
    y=ring_element({(3,):1,(4,):2,(6,)*4:1,(1,)*7:9},p,q)
    x[0][(2,)*7]=17
    y[4][(1,)*8]=-2
    z=multiply(x,y,p,q)
    assert z[0][(2,)*7+(3,)]==17
    # A_14 and seven whole disks give a nonzero first mixed monomial.
    a=ring_element({(0,):1},28,14)
    for i in range(1,7):
        a=multiply(a,ring_element({(i,):1},28,14),28,14)
    assert a[:-1]==[{}]*7 and a[-1]=={common:1}
    assert multiply(a,a,28,14)==[{}]*8
    assert multiply(a,a,30,15)[-1]=={tuple(sorted(2*common)):1}
    changed=[v.copy() for v in x]
    changed[5][(1,2)]+=1
    rejected(lambda:valid(changed,p,q))
    altered=[v.copy() for v in a]
    altered[-1][common]+=1
    assert valid(altered,28,14) and a[:-1]==altered[:-1]
    assert a[-1][common]!=altered[-1][common]
    # Diagonal h'=h^2 to h factors through the full jet A_(h^2).
    for h in (7,8,14,19):
        j=h*h
        v=ring_element({(0,):1,(2,4):9,common:7,(5,)*(j-1):13,
                        (0,)*j:5,(4,)*(j+2):11},j*j,j)
        v[3][(0,)*j]=4
        assert valid(v,j*j,j)
        assert restrict(v,j,h)==ring_element(v[-1],j,h)
        assert trunc(v[-1],h)==restrict(v,j,h)[-1]
        rejected(lambda:valid(v,j*j,j+1))
    actual=[0]*4
    for k in range(p):
        for m in cwr(range(7), k):
            actual[0]+=1
            if k<q: actual[1]+=1
            if len(set(m))==7: actual[2]+=1
            if k>=q: actual[3]+=7-len(set(m))
    assert actual==[dim(7,14),low,dim(7,14-7),7*(dim(6,p)-dim(6,7))]
    # Private terms of degree 14 on a branch are in J_7^2.
    count=0
    for m in cwr(range(6),14):
        b,c=m[:7],m[7:]
        assert len(b)==len(c)==7 and b+c==m
        count+=1
    assert count==comb(19,5)
    return dict(shared_coefficients=low,first_hidden=list(common),
                example_full_order=13,full_coefficients=actual[0],
                hidden_coefficients_through_order_13=actual[2],
                branch_cutoff=p,private_branch_coefficients=actual[3],
                dimension_S7_mod_J7_squared=actual[1]+actual[3],
                first_square_degree=14,factorizations_tested=count,
                diagonal_tests=[7,8,14,19],rejected_inconsistent_jet=True,
                detected_lost_full_component=True)


def weights(d):
    def w(k):
        return [k-1,k,k]
    return w(d-1)+w(d)


def matvec(a, b):
    return [sum(u*v for u,v in zip(row,b)) for row in a]


def action(a, roots, b):
    for r in roots:
        b=[x-r*y for x,y in zip(matvec(a,b),b)]
    return b


def limit_test():
    # Include the lim^1 contribution in the first part of the extension.
    k1,k0=weights(2),weights(3)
    roots=[2**j for j in k1+k0]
    n=len(roots)
    # A maximal nonsplit triangular example. Every factor matters.
    mat=[[r*int(i==j)+int(i+1==j) for j in range(n)]
         for i,r in enumerate(roots)]
    for j in range(n):
        b=[int(i==j) for i in range(n)]
        assert not any(action(mat,roots,b))
    assert any(action(mat,roots[6:],b))
    failures=0
    for j in range(n):
        assert any(action(mat,roots[:j]+roots[j+1:],b))
        failures+=1
    scale=prod(16-r for r in roots)
    assert scale==15*14**4*12**5*8**2>0
    assert action([[16]],roots,[1])==[scale]
    assert action([[16]],roots+[16],[1])==[0]
    poly=[1]
    for r in roots:
        poly=[u-r*v for u,v in zip([0]+poly,poly+[0])]
    for z in roots+[16]:
        assert sum(c*z**j for j,c in enumerate(poly))==(scale if z==16 else 0)
    return dict(relative_K1_weights=k1,relative_K0_weights=k0,roots=sorted(roots),
                normalization=scale,coefficients_ascending=poly,
                deleted_root_faults=failures,ordinary_projector_misses_extension=True)


def patch_test():
    # A finite dimensional model of the two cartesian squares and their
    # common A-coordinate. Test by enumerating fibers over F_3.
    from itertools import product
    F=range(3)
    # Lower right keeps the common coordinate and reduces an algebraic
    # branch from two coordinates to one. The bottom left remembers two
    # coefficients at the center as well as one free coordinate.
    def vertical(y):
        return y[0],y[1]
    def horizontal(z):
        return (z[0]+z[2])%3,(z[1]+2*z[2])%3
    tr=list(product(F,repeat=3))
    bl=list(product(F,repeat=3))
    br=list(product(F,repeat=2))
    middle=[(y,z) for y in tr for z in bl if vertical(y)==horizontal(z)]
    top=[y for y in tr if y[0]==y[2]]
    outer=[(y,z) for y in top for z in bl if vertical(y)==horizontal(z)]
    above=[(y,m) for y in top for m in middle if y==m[0]]
    assert set(outer)=={(a,m[1]) for a,m in above}
    assert len(middle)==len(tr)*len(bl)//len(br)==81
    assert len(outer)==len(above)==27
    bad=[(y,z) for y in tr for z in bl if vertical(y)[1]==horizontal(z)[1]]
    assert len(bad)==3*len(middle)
    return dict(matching_pairs=len(middle),outer_pairs=len(outer),
                pairs_if_missing_full_coordinate=len(bad))


def main():
    out=dict(base=spaces(),projector=limit_test(),square=patch_test())
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/111_tower.json').write_text(json.dumps(out,indent=2)+'\n')
    print('Seven branches, fixed center and the full degree-13 disk passed.')


if __name__=='__main__':
    main()

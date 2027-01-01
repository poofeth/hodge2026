#!/usr/bin/env python3
"""Check the lift of both edge traces, and a separate four-corner norm test.

All tests are finite identities in rational Ext tables. The n=2 sample
tests the recipe, not a proposed enumeration of its n=8 input.
"""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
E = (1,0,0,1)
Z = (1,0,0,-1)
X = (0,1,1,0)
zero = (0,)*4


def plus(a, b, t=1):
    return tuple(x+t*y for x,y in zip(a,b))


def times(a, t):
    return tuple(t*x for x in a)


def dot(a, b):
    return sum(x*y for x,y in zip(a,b))


def projector(v):
    return tuple(Q(x*y, dot(v,v)) for x in v for y in v)


def check_plane(fault=''):
    masses = [3]
    arrows = []
    proj = [zero]
    for (a,b),p in [((1,0),1),((3,4),2)]:
        for v in [(a,b), (-b,a), (a-b,a+b), (-a-b,a-b)]:
            masses.append(p)
            proj.append(projector(v))
    top = len(masses)
    masses.append(3)
    proj.append(E)
    assert len(set(proj)) == len(proj)
    for j in range(1,top):
        t = tuple(masses[j]*dot(proj[j],c) for c in (Z,X))
        arrows.extend([(0,j,proj[j],t),(j,top,plus(E,proj[j],-1),times(t,-1))])
    adj = defaultdict(set)
    labels = 0
    ncoeff = 0
    for a,b in [(1,0),(0,1),(-3,4),(0,0)]:
        sq = defaultdict(lambda:zero)
        bal = defaultdict(lambda:zero)
        D = defaultdict(set)
        for n,(i,j,R,t) in enumerate(arrows):
            u,v=masses[i],masses[j]
            c=-Q(dot(t,(a,b)),2*u*v)
            if fault=='multiplicity' and n==0:
                c*=u
            # Coefficient vectors at each label in a forward orthonormal
            # basis and its reverse, obtained by quaternionic conjugation.
            upper,lower=[],[]
            for x,y in product(range(u),range(v)):
                k=2*(x*v+y)
                if fault=='label' and n==0 and x==1:
                    k=0
                f={k:1,k+1:c}
                g={k:c,k+1:1}
                if fault=='balance' and n==0:
                    g[k+1]*=2
                    f[k+1]*=Q(1,2)
                upper.append((x,y,f))
                lower.append((y,x,g))
                if f[k] and g[k+1]:
                    D[i,j].add((x,y))
                    D[j,i].add((y,x))
                if (a,b)==(1,0):
                    labels+=2
            for r,s,sign in ((upper,lower,1),(lower,upper,-1)):
                m=j if sign==1 else i
                for x,y,f in r:
                    for z,h,g in s:
                        if x==h:
                            prod0=sum(d*g.get(e,0) for e,d in f.items())
                            key=m,y,z
                            sq[key]=plus(sq[key],R,sign*prod0)
                    for z,h,g in r:
                        if x==z:
                            h0=sum(d*g.get(e,0) for e,d in f.items())
                            key=m,y,h
                            bal[key]=plus(bal[key],R,h0)
                        if y==h:
                            key=(i if sign==1 else j),x,z
                            h0=sum(d*g.get(e,0) for e,d in f.items())
                            bal[key]=plus(bal[key],R,-h0)
            assert len(D[i,j])==len(D[j,i])==u*v
            adj[i].add(j)
            adj[j].add(i)
        C=plus(times(Z,a),X,b)
        for j,m in enumerate(masses):
            if j in (0,top):
                curv=times(C,-1 if j==0 else 1)
            else:
                P=proj[j]
                T=plus(E,P,-1)
                curv=plus(times(P,dot(P,C)),times(T,dot(T,C)),-1)
            for y,z in product(range(m),repeat=2):
                assert sq[j,y,z]==(times(curv,-1) if y==z else zero), 'diagonal square'
                assert bal[j,y,z]==zero, 'diagonal balance'
                ncoeff+=8
    seen={0}
    for _ in masses:
        seen=seen.union(*(adj[x] for x in seen))
    assert len(seen)==len(masses)
    return dict(masses=masses, edges=len(arrows), rank=sum(masses),
                forward_labels=labels, square_and_balance_entries=ncoeff,
                status='diagonal equations only')


def simplify(d):
    return {ij:a for ij,a in d.items() if a}


def add(a,b,t=1):
    h=defaultdict(Q,a)
    for i,v in b.items():
        h[i]+=t*v
    return simplify(h)


def natural(a):
    # Entry (target, source, exterior bit mask).
    d=defaultdict(Q)
    for (i,j,s),v in a.items():
        assert s.bit_count()==1
        k=s.bit_length()-1
        d[j,i,1<<(k^1)]+=(-1)**k*v
    return simplify(d)


def mul(a,b):
    d=defaultdict(Q)
    for (i,k,s),v in a.items():
        for (l,j,t),w in b.items():
            if l!=k or s&t:
                continue
            inv=sum((t&((1<<r)-1)).bit_count() for r in range(4) if s>>r&1)
            d[i,j,s|t]+=(-1)**inv*v*w
    return simplify(d)


def ip(a,b):
    return sum(v*b.get(i,0) for i,v in a.items())


def diamond(sign):
    # Two surfaces. The two forward labels on each surface are sent
    # to paired orthonormal exterior generators. Their natural reverses
    # are the other generator and minus the first, respectively.
    b={}
    for i in range(4):
        for d in range(2):
            if i>>d&1:
                continue
            j=i^(1<<d)
            phase=sign if i==0 and d==0 else 1
            b[j,i,1<<(2*d)]=phase
            b[i,j,1<<(2*d)]=-phase
    g=natural(b)
    f={i:v*Q(1,2) for i,v in add(b,g).items()}
    u=natural(f)
    assert b==add(f,u,-1)
    B=mul(b,b)
    E0=mul(f,f)
    F0=mul(u,u)
    D=add(mul(f,u),mul(u,f))
    for a in (B,E0,F0,D,add(mul(b,g),mul(g,b))):
        assert all(i!=j and s.bit_count()==2 for i,j,s in a)
    assert ip(E0,D)==ip(F0,D)==ip(E0,F0)==0
    assert ip(E0,E0)==ip(F0,F0)
    assert ip(B,B)==2*ip(D,D)==4*ip(E0,E0)
    assert (not B)==(sign==1)
    return dict(product_phase=sign, off_diagonal_entries=len(B),
                squared_norms=list(map(str,[ip(E0,E0),ip(D,D),ip(B,B)])))


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    sample=check_plane()
    controls={}
    for name in ['multiplicity','label','balance']:
        try:
            check_plane(name)
        except AssertionError as exc:
            controls[name]=str(exc) or 'matrix units'
        else:
            raise AssertionError(name)
    assert controls['multiplicity']=='diagonal square'
    assert controls['balance']=='diagonal balance'
    ok=diamond(1)
    bad=diamond(-1)
    assert bad['squared_norms']==['4','8','16']
    out=dict(plane_sample=sample, rejected=controls, product_test=ok,
             altered_face=bad, n8_square_zero_claim=False)
    path=ROOT/'receipts/33_arrows.json'
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(out,indent=2)+'\n')
    print('33 edge labels and face test passed',sample['rank'],bad['squared_norms'])


if __name__=='__main__':
    main()

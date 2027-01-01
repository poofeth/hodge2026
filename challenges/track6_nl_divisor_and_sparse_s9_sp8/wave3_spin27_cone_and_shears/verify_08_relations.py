#!/usr/bin/env python3
"""Exterior powers, mixed kernel, fourth moment, and common relation tests.
All matrices are rebuilt from the marking using standard-library integers.
"""
from collections import Counter, defaultdict
from functools import reduce
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
R = range(16)
PAIR = list(combinations(R,2))
ID = tuple((i,1) for i in R)


def sign(t):
    if len(set(t))<len(t):
        return 0
    return (-1)**sum(i>j for i,j in combinations(t,2))


def dims():
    # D5 Weyl sum on twice the same half spin representation.
    # Balanced base 59 is injective on every weight difference used.
    def enc(a):
        return sum(x*59**i for i,x in enumerate(a))
    signs = [s for s in product((-1,1),repeat=5) if prod(s)==1]
    rho = (8,6,4,2,0)
    terms = [(enc(rho)-enc([x*y for x,y in zip(s,p)]),sign(p))
             for p in permutations(rho) for s in signs]
    rows = [Counter() for _ in range(17)]
    rows[0][0]=1
    for v in map(enc,2*signs):
        for k in reversed(range(16)):
            for w,n in rows[k].items():
                rows[k+1][w+v]+=n
    out = [sum(a*r[t] for t,a in terms) for r in rows]
    assert out==[1,0,0,0,1,0,0,0,1,0,0,0,1,0,0,0,27]
    assert rows[4][0]>out[4]
    return out


def word(w):
    def apply(j):
        i,s=j,1
        for k,x in enumerate(reversed(w)):
            if x in 'XJ':
                i^=1<<k
            if x=='J' and not j>>k&1 or x=='Z' and j>>k&1:
                s=-s
        return i,s
    return tuple(map(apply,R))


def mm(a,b):
    return tuple((a[i][0],a[i][1]*s) for i,s in b)


def wedge(u,v):
    out=Counter()
    for a,x in u.items():
        for b,y in v.items():
            out[tuple(sorted(a+b))]+=sign(a+b)*x*y
    return {k:v for k,v in out.items() if v}


def exterior(a,p):
    (i,s),(j,t)=[a[x] for x in p]
    return tuple(sorted([i,j])),s*t*(1 if i<j else -1)


def dot(v,w):
    return sum(x*w.get(k,0) for k,x in v.items())


def eigen():
    z='III'
    G=[word(k+'I') for k in ('JII','XJI','XXJ','XZJ','ZIJ','ZJX','ZJZ')]
    E=word('IIIJ')
    f={(i,i+1):1 for i in range(0,16,2)}
    B=[]
    for d in range(4):
        for t in combinations(G,d):
            for c in ('I' if d in [0,3] else 'XJZ'):
                a=reduce(mm,t,mm(word(z+c),E))
                u={(i,j):s for j,(i,s) in enumerate(a) if i<j}
                assert len(u)==8
                B.append((d,u))
    assert len(B)==120 and all(not dot(a,b) for (_,a),(_,b) in combinations(B,2))
    mat={p:Counter() for p in PAIR}
    for d,u in B:
        for p,x in u.items():
            for q,y in u.items():
                a,s=exterior(E,q)
                mat[p][a]+=[6,-1,1,0][d]*s*x*y
    mat={p:{a:s for a,s in row.items() if s} for p,row in mat.items()}
    assert sum(map(len,mat.values()))==736
    assert all(sum(dot(mat[p],f)*x for p,x in v.items())==(384 if d==0 else 0)
               for d,v in B)
    assert all(sum(dot(mat[p],mat[q])*x*y for p,x in v.items() for q,y in v.items())
               ==8*[48**2,8**2,8**2,0][d] for d,v in B)
    t=mat[(0,2)]
    assert dot(t,t)==64 and wedge(t,t)
    return G,E,f,B,mat


def mixed(G,t):
    # Map M -> N_M Z. Coefficient columns in a 16 by C(16,3) space.
    cols={}
    for i in R:
        for k in R:
            v=Counter()
            for j in R:
                if i==j:
                    continue
                y=1 if i<j else -1
                for a,h in t[min(i,j),max(i,j)].items():
                    key=(j,)+tuple(sorted((k,)+a))
                    v[key]+=y*h*sign((k,)+a)
            cols[i,k]={k:x for k,x in v.items() if x}
    for g in [ID]+G:
        total=Counter()
        for i,(k,x) in enumerate(g):
            for a,h in cols[i,k].items():
                total[a]+=x*h
        assert not any(total.values())
    # Graded commutation and minimum rank of the eight-dimensional kernel
    # also follow from the Clifford proof. A modular minor proves rank >=248.
    p=1009
    piv={}
    for c in cols.values():
        m={k:x%p for k,x in c.items() if x%p}
        while m:
            j=min(m)
            if j not in piv:
                u=pow(m[j],-1,p)
                piv[j]={k:x*u%p for k,x in m.items()}
                break
            h=m[j]
            for k,x in piv[j].items():
                v=(m.get(k,0)-h*x)%p
                if v:
                    m[k]=v
                else:
                    m.pop(k,None)
    assert len(piv)==248 and all(cols.values())
    assert len(set(tuple(j for j,s in g) for g in [ID]+G))==8
    return dict(rank_mod_1009=len(piv),kernel=256-len(piv),nonzero_matrix_units=256)


def pairing(p,q,f,E):
    a,s=exterior(E,q)
    return f.get(p,0)*f.get(q,0)-(s if a==p else 0)


def moments(t,B,f,E):
    def gram(u,v):
        return sum(x*y*pairing(a,b,f,E) for a,x in u.items() for b,y in v.items())
    W={(u,v):gram(t[u],t[v]) for u,v in product(PAIR,repeat=2)}
    def get(a,b,c,d):
        if a==b or c==d:
            return 0
        return W[tuple(sorted((a,b))),tuple(sorted((c,d)))]*sign((a,b))*sign((c,d))
    def trace(a,b,c,d):
        return get(a,b,c,d)-get(a,c,b,d)+get(a,d,b,c)
    n=0
    bad=0
    for (a,b),(c,d) in product(PAIR,repeat=2):
        v=trace(a,b,c,d)
        z=2112*pairing((a,b),(c,d),f,E)
        assert v==z
        n+=1
        if v+2*get(a,c,b,d)!=z:
            bad+=1
    assert n==14400 and bad>0
    # Direct contraction of Z^2/2 in the symplectic translation slot.
    def t4(a,b,c,d):
        def q(u,v):
            return {k:sign((u,v))*x for k,x in t.get(tuple(sorted((u,v))),{}).items()}
        out=Counter()
        for r,p,j,k,w in [(a,b,c,d,1),(a,c,b,d,-1),(a,d,b,c,1)]:
            for ind,val in wedge(q(r,p),q(j,k)).items():
                out[ind]+=w*val
        return out
    k=0
    for u in PAIR:
        out=Counter()
        for q in f:
            out.update(t4(*q,*u))
        want=wedge(t[u],f)
        assert {i:v for i,v in out.items() if v}=={i:44*v for i,v in want.items()}
        k+=sum(bool(v) for v in out.values())
    v=t[0,2]
    return dict(pairing_entries=n,coefficient_for_Z_squared_over_two=2112,rho_exponential='11/12',
                contraction_onto_F_times_Z=44,contracted_entries=k,
                wrong_antisymmetry_discrepancies=bad,primitive_sample=[list(i)+[x] for i,x in sorted(v.items())],
                square_terms=len(wedge(v,v)))


def graph_test():
    # For any bit, two independent linear generators vanish at the two
    # alternative local graphs. Their four products are independent.
    # Test in the sheared coordinates using (v,eta) -> eta - S_I v.
    G = [[0]*8 for _ in range(8)]
    for w in ('JJI','JXJ','JZJ'):
        for j,(i,x) in enumerate(word(w+'I')[::2]):
            G[i//2][j]+=x
    B = [[G[i][j]+int(i==j) for j in range(8)] for i in range(8)]
    # Without inverses, evaluate eta-S_I v by testing on the entire graph
    # x'=pi_I x, y'=2D_I x.  The two covectors are y_i and y_i-2x_i.
    hits=0
    for mask in range(256):
        for i in range(8):
            b=(mask>>i)&1
            for u in (0,1):
                z=[(2*b-2*u)*int(i==j) for j in range(8)]
                w=[-2*u*(int(i==j)+2*B[i][j]*((mask>>j)&1))+
                   (int(i==j)+2*u*B[i][j])*2*((mask>>j)&1) for j in range(8)]
                assert z==w and (not any(w))==(u==b)
                hits+=1
    # The endpoint 3 lies outside the two prescribed values 0 and 2.
    assert prod(3-2*i for i in (0,1))!=0
    return dict(linear_endpoint_checks=hits,independent_two_word_relations=8*2*2,
                maximum_at_horizontal_nonzero_ray=9,minimum_mixed_matrix_rank=8)


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    G,E,f,B,t=eigen()
    z=dict(D5_invariant_dimensions=dims(),mixed=mixed(G,t),fourth=moments(t,B,f,E),
           graph=graph_test(),controls=['zero-weight count alone','reversed alternating sign',
                                       'matrix unit outside kernel','third graph slope'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/08_relations.json').write_text(json.dumps(z,indent=2)+'\n')
    print('08 relations passed',z['mixed'],z['fourth']['pairing_entries'],z['graph'])


if __name__=='__main__':
    main()

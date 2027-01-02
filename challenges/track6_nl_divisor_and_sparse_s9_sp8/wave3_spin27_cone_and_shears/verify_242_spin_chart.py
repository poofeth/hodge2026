#!/usr/bin/env python3
"""Full linear kernel of the given spin four-form in the marked Siegel chart."""
from collections import Counter
from itertools import combinations, product
from pathlib import Path
import json

def sign(I):
    if len(set(I))<len(I):return 0
    return (-1)**sum(i>j for i,j in combinations(I,2))
def word(w):
    out={}
    for j in range(16):
        i,z=j,1
        for k,b in enumerate(reversed(w)):
            v=(j>>k)&1
            if b in 'XJ':i^=1<<k
            if b=='J'and not v or b=='Z'and v:z=-z
        out[j]=(i,z)
    return out

def wedge(a,b):
    r=Counter()
    for u,x in a.items():
        for v,y in b.items():
            z=sign(u+v)
            if z:r[tuple(sorted(u+v))]+=x*y*z
    return {k:c for k,c in r.items()if c}
def lower(a,M):
    r=Counter()
    for u,x in a.items():
        for k,j in enumerate(u):
            if j not in M:continue
            v,t=M[j]
            w=u[:k]+(v+16,)+u[k+1:]
            z=sign(w)
            if z:r[tuple(sorted(w))]+=x*t*z
    return {k:c for k,c in r.items()if c}
def combine(terms):
    r=Counter()
    for x,T in terms:
        for k,v in T.items():r[k]+=x*v
    return {k:c for k,c in r.items()if c}
def rank(cols,p=101):
    piv={}
    for col in cols:
        v={k:c%p for k,c in col.items() if c%p}
        while v:
            k=min(v);a=v[k]
            if k not in piv:
                piv[k]={j:c*pow(a,-1,p)%p for j,c in v.items()}
                break
            for j,c in piv[k].items():
                v[j]=(v.get(j,0)-a*c)%p
                if not v[j]:del v[j]
    return len(piv)
def verify():
    eps=word('IIIJ')
    E={(i,j):s for j,(i,s)in eps.items() if i<j}
    F={(i+16,j+16):s for (i,j),s in E.items()}
    L={(i,j+16):s for j,(i,s)in eps.items()}
    gs=[w+'I' for w in ('JII','XJI','XXJ','XZJ','ZIJ','ZJX','ZJZ')]
    A=[lower(E,word(w))for w in gs]
    Z=combine([(-4,wedge(E,F)),(1,wedge(L,L))]+[(1,wedge(u,u))for u in A])
    assert sum(v*v for v in Z.values())==7680
    rows=[''.join(w)for w in product('IXJZ',repeat=4)]
    polar=[w for w in rows if not lower(L,word(w))]
    assert len(polar)==136 and all(w in polar for w in gs)
    ok=[w for w in polar if not lower(Z,word(w))]
    assert set(ok)==set(gs)
    # The entries are real integers. One modular lower rank suffices.
    assert rank([lower(Z,word(w))for w in polar])==129
    assert rank([wordvec(w) for w in rows])==256
    assert 'IIII' not in polar and not lower(Z,word('IIII'))
    # If the coefficient of EF is changed, exact tangent directions are lost.
    bad=combine([(1,Z),(1,wedge(E,F))])
    assert all(lower(bad,word(w))for w in gs)
    return dict(polar=len(polar),matrix_rank=129,kernel=sorted(ok),integer_norm=7680,
                nonpolar='IIII',wrong_sign_lost=len(gs))
def wordvec(w):return {(i,j):v for j,(i,v)in word(w).items()}
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(chart=verify())
    f=Path(__file__).resolve().parent/'receipts/242_spin_chart.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('242 passed',out)

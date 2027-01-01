#!/usr/bin/env python3
"""Check the simultaneous matrix map for the filtration of V."""
from itertools import combinations_with_replacement as cwr
from math import comb
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent


def check_layout(rank):
    pos=[max(0,(-1)**(j-1)*comb(5,j)) for j in range(1,6)]
    neg=[max(0,(-1)**j*comb(5,j)) for j in range(1,6)]
    assert all(sum((a-b)*j**k for j,(a,b) in enumerate(zip(pos,neg),1))==int(k==0) for k in range(5))
    assert sum(pos)==16 and sum(neg)==15
    sizes=[rank*(p+q) for p,q in zip(pos,neg)]
    r=sum(sizes)
    k,h=r-4,r+4
    assert r==31*rank and sizes[-1]==rank
    assert k-sum(sizes[:-1])==rank-4>0
    assert h<=2*r
    assert sum(j*x for j,x in enumerate(sizes,1))==80*rank
    assert sum(j*x for j,x in enumerate(sizes,1))!=sum(j*x for j,x in enumerate(sizes[:-1],1))
    return dict(input_rank=rank,r=r,source=k,target=h,by_degree=sizes,
                free_test_columns=rank-4,first_degree_coefficient=80*rank)


def reduced_rank(columns):
    # Sparse elimination over a prime field. A nonzero maximum minor
    # modulo this prime proves full column rank over the rationals.
    p=1009
    basis={}
    for col in columns:
        col=dict(col)
        while col:
            a=min(col)
            if a not in basis:
                inv=pow(col[a],-1,p)
                basis[a]={i:c*inv%p for i,c in col.items()}
                break
            t=col[a]
            for i,u in basis[a].items():
                z=(col.get(i,0)-t*u)%p
                if z: col[i]=z
                else: col.pop(i,None)
    return len(basis)


def add(col,key,z):
    q=col.get(key,0)+z
    if q:col[key]=q
    else:col.pop(key,None)


def sample(fault=''):
    # Polynomial bundle model with two lower summands and five top ones.
    deg=[2,2,4,4,4,4,4]
    r=len(deg);k=r-4;h=r+4
    g=[(0,0,(2,2)),(1,1,(2,2))]
    top=[(2,)*4,(3,)*4,(4,)*4,(2,2,2,3),(2,2,2,4)]
    if fault=='test': top[-1]=top[-2]
    g.extend((j+2,2,u) for j,u in enumerate(top))
    f=[(j,j,(0,)*deg[j]) for j in range(r)]
    f.extend((j,r+j,(1,)*deg[j]) for j in range(h-r))
    if fault=='row':f=f[:-1]
    if fault=='mixed':
        # Both maps are injective separately but a mixed word cancels.
        f[-1]=(0,h-1,(2,2))
    left=[];right=[]
    for i,v in enumerate(deg):
        for j,w in enumerate(deg):
            if v<w:continue
            for m in cwr(range(5),v-w):
                col={}
                for l,b,t in g:
                    if l==j:add(col,(i,b,tuple(sorted(m+t))),1)
                left.append(col)
    for j in range(h):
        for b in range(k):
            col={}
            for i,l,t in f:
                if j==l:add(col,(i,b,t),-1)
            right.append(col)
    ranks=[reduced_rank(z) for z in [left,right,left+right]]
    counts=list(map(len,[left,right,left+right]))
    return dict(columns=counts,ranks=ranks,nullities=[a-b for a,b in zip(counts,ranks)])


def main():
    layouts=[check_layout(k) for k in (5,6,20,137)]
    checks={z or 'main':sample(z) for z in ('','test','row','mixed')}
    assert checks['main']['nullities']==[0,0,0]
    assert checks['test']['nullities']==[5,0,5]
    assert checks['row']['nullities']==[0,3,3]
    assert checks['mixed']['nullities'][:2]==[0,0]
    assert checks['mixed']['nullities'][2]>0
    # In the complex for RHom(U,K), H^0 and H^1 of E dual vanish.
    assert [(i,q) for i in range(3) for q in range(5)
            if i+q==1 and not (i==0 and q<4)]==[(1,0)]
    result=dict(layouts=layouts,polynomial_model=checks)
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/113_persistence.json').write_text(json.dumps(result,indent=2)+'\n')
    print('113 passed',checks['main'],checks['mixed'])


if __name__=='__main__':
    main()

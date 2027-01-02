#!/usr/bin/env python3
"""Project the five-direction input to four-spaces and check the two cuts."""
from collections import Counter
from itertools import combinations,product
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent


def eye(n):
    return tuple(tuple(int(i==j) for i in range(n)) for j in range(n))


def add(a,b,c=1):
    return tuple(tuple(x+c*y for x,y in zip(r,s)) for r,s in zip(a,b))


def mul(c,a):
    return tuple(tuple(c*x for x in r) for r in a)


def tr(a):
    return tuple(zip(*a))


def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))


def mm(a,b):
    cols=tr(b)
    return tuple(tuple(dot(i,j) for j in cols) for i in a)


def kron(a,b):
    return tuple(tuple(x*y for x in r for y in s) for r in a for s in b)


def w(name):
    v=((1,),)
    for a in name:v=kron(v,{'I':eye(2),'X':((0,1),(1,0)),'J':((0,1),(-1,0)),'Z':((1,0),(0,-1))}[a])
    return v


def pr(x):
    d=dot(x,x)
    assert 12%d==0
    return tuple(tuple(12*a*b//d for b in x) for a in x)


def refs():
    e=eye(4)
    rr=[tuple(a+t*b for a,b in zip(x,y)) for x,y in combinations(e,2) for t in [1,-1]]
    short=list(e)+[(1,*z) for z in product([1,-1],repeat=3)]
    top=mul(12,e)
    PP={top:8,mul(0,e):8}
    for v in short:PP[add(top,pr(v),-1)]=8
    for v in rr:
        PP[pr(v)]=8
        u=tuple(dot(a,v) for a in w('IJ'))
        PP[add(pr(u),pr(v))]=16
    for v,u in combinations(rr,2):
        if dot(v,u):
            M=tuple(tuple(4*(2*a*c+2*b*d-dot(v,u)*(a*d+b*c))
                    for c,d in zip(v,u)) for a,b in zip(v,u))
            assert M not in PP or PP[M]==9
            PP[M]=9
    assert Counter(PP.values())=={8:26,16:6,9:16} and sum(PP.values())==448
    out={add(mul(2,p),top,-1):m for p,m in PP.items()}
    assert all(mm(t,t)==mul(144,e) for t in out)
    return out


def maps():
    for a,b,k in [((1,1),(0,0),1),((1,-1),(0,0),1),((1,0),(0,1),1),
                  ((1,0),(0,-1),1),((1,0),(0,0),2),((0,1),(0,0),2)]:
        D=add(kron(eye(4),tuple((x,) for x in a)),kron(w('IJ'),tuple((x,) for x in b)))
        assert mul(k,mm(tr(D),D))==mul(2,eye(4))
        yield k,D


def target():
    G=[w(t) for t in ('XIII','JIII','ZXII','ZZII','ZJJI','ZJXJ','ZJZJ')]
    colors=[w(t) for t in ('IIIJ','IIJX','IIJZ')]
    T=Counter()
    for k,c in enumerate((6,-1,1,0)):
        for s in combinations(G,k):
            for f in ([eye(16)] if k in (0,3) else colors):
                H=mm(f,w('JIII'))
                for g in s:H=mm(g,H)
                assert tr(H)==mul(-1,H)
                z=[((i,j),H[i][j]) for i,j in combinations(range(16),2) if H[i][j]]
                for (i,x),(j,y) in product(z,repeat=2):T[i,j]+=c*x*y
    assert sum(a*a for a in T.values())==7680
    return T


def ext(T,H,n):
    rows=[[(i,x) for i,x in enumerate(r) if x] for r in H]
    for i,j in combinations(range(len(H)),2):
        for (a,x),(b,y) in product(rows[i],rows[j]):
            if a!=b:
                T[(i,j),(min(a,b),max(a,b))]+=n*x*y*(1 if a<b else -1)


def orthogonal(a):
    e=dot(a,a)
    return tuple(tuple(e*int(i==j)-2*x*y for i,x in enumerate(a)) for j,y in enumerate(a)),e


def det2(c,x,y):
    return c[x][0]*c[y][1]-c[x][1]*c[y][0]


def two_cuts(A,B,c,d):
    # Check the sum of the transverse plane projectors in the first
    # orthonormal four-space, with its Gram scale included separately.
    P=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
    z=[[0]*6 for k in range(6)]
    for u,v in product(A,B):
        w=list(zip(u,v))
        y=[det2(w,*p) for p in P]
        y=[y[5],-y[4],y[3],y[2],-y[1],y[0]]
        for i,j in product(range(6),repeat=2):
            z[i][j]+=y[i]*y[j]
    assert tuple(map(tuple,z))==mul(2*c*c*d*d,eye(6))


def main():
    T=target()
    W=Counter()
    R=refs()
    H=orthogonal([137,56,151,165,117,66,116,76,101,95,118,88,125,69,127,84])
    K=orthogonal([96,59,106,121,109,124,94,83,116,100,101,129,56,152,104,135])
    for a,c in (H,K):assert mm(a,tr(a))==mul(c*c,eye(16))
    velocity=[w(s) for s in ('ZIII','IIII','XXII','XZII','XJJI')]
    neutral=[w('Z'+s) for s in ('JXJ','JZJ')]
    for v in neutral:
        assert all(mm(v,t)==mm(t,v) for t in velocity)
        ext(W,v,36*1536)
    hit=0
    dim=Counter()
    current=Counter()
    for k,D in maps():
        S=mul(k,kron(eye(2),mm(D,tr(D)))) # twice the supporting eight-projector
        assert all(mm(t,S)==mm(S,t) for t in velocity)
        assert mm(S,S)==mul(2,S) and sum(S[i][i] for i in range(16))==16
        ext(W,S,-36*4*448)
        mean=mul(0,S)
        for U,r in R.items():
            F=mul(k,kron(w('Z'),mm(D,mm(U,tr(D)))))
            mean=add(mean,F,r)
            V=add(mul(12,S),F) # 48 times the four-projector
            assert tr(V)==V and mm(V,V)==mul(48,V)
            n=sum(V[i][i] for i in range(16))
            assert n==4*48
            dim[n//48]+=r
            ext(W,V,r)
            ext(current,V,r)
            left=mm(H[0],V)
            right=mm(K[0],V)
            norms_l=[dot(u,u) for u in left]
            norms_r=[dot(v,v) for v in right]
            for i,j in product(range(16),repeat=2):
                # The scaled Gram determinant certifies transverse intersection.
                assert norms_l[i]*norms_r[j]>dot(left[i],right[j])**2
                hit+=1
        assert not any(any(h) for h in mean)
    tabs=set(T)|set(W)
    assert all(W[i]==-36*512*T[i] for i in tabs)
    assert sum(v for (i,j),v in current.items() if i==j)==48**2*2688*6
    two_cuts([x[:4] for x in H[0]],[x[:4] for x in K[0]],H[1],K[1])
    # Dropping one support correction, or reversing the common twist on
    # just one vertex, changes the exterior sum.
    bad=W.copy()
    ext(bad,S,36*4*448)
    omitted=sum(bad[i]!=-36*512*T[i] for i in set(bad)|set(T))
    bad=W.copy()
    ext(bad,V,-r)
    ext(bad,add(mul(12,S),F,-1),r)
    wrong=sum(bad[i]!=-36*512*T[i] for i in set(bad)|set(T))
    assert min(omitted,wrong)>0

    out=dict(rank=sum(dim.values()),maps=6,reflections=len(R),ranks=dict(sorted(Counter(R.values()).items())),
             projected_rank_histogram=dict(dim),four_spaces=6*len(R),
             supports_commute=5,transverse_tests=hit,orthogonal_scales=[H[1],K[1]],
             axes=120,identity=dict(projectors=64,eight_projectors=-16*448,neutral=1536,TZ=-512),
             faults=dict(missing_eight_space=omitted,opposite_one=wrong))
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/94_fourspaces.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out)


if __name__=='__main__':
    main()

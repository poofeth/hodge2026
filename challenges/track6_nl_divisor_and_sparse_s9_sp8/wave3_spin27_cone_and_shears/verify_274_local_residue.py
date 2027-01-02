#!/usr/bin/env python3
"""Two-variable Koszul transfer and the signed local trace, with nilpotents."""
from itertools import product, combinations
from pathlib import Path
import json

# Every identity below is polynomial after the two indicated inverses.
# Z/125 with x=5 tests x^3=0 and preserves x^2.
mod=125
x=5


def clean(a):return {k:v%mod for k,v in a.items()if v%mod}


def plus(*a):
    z={}
    for m in a:
        for k,v in m.items():z[k]=z.get(k,0)+v
    return clean(z)


def scale(s,a):return clean({k:v*s for k,v in a.items()})


def sub(a,b):return plus(a,scale(-1,b))


def mul(a,*bs):
    for b in bs:
        tab={};z={}
        for (j,k),w in b.items():tab.setdefault(j,[]).append((k,w))
        for (i,j),v in a.items():
            for k,w in tab.get(j,()):z[i,k]=z.get((i,k),0)+v*w
        a=clean(z)
    return a


def diag(n):return {(i,i):1 for i in range(n)}


def power(a,i,n):
    q=diag(n)
    for _ in range(i):q=mul(q,a)
    return q


def kron(c,a,n,m):
    return clean({(s*n+i,t*m+j):u*v for (s,t),u in c.items()for (i,j),v in a.items()})


def tr(a,degrees):return sum((-1)**d*a.get((i,i),0) for i,d in enumerate(degrees))%mod


def inv(u,U):
    assert not power(U,5,7)
    return plus(*(scale(pow(u,-j-1,mod),power(U,j,7))for j in range(5)))


e1={(1,0):1,(3,2):1}
e2={(2,0):1,(3,1):-1}
c1={(j,i):v for (i,j),v in e1.items()}
c2={(j,i):v for (i,j),v in e2.items()}
sign={(0,0):1,(1,1):-1,(2,2):-1,(3,3):1}
top={(0,3):1}
fdeg=[0,0,0,0,1,1,1]
degs=[j-k for k in [0,1,1,2]for j in fdeg]


def test():
    dg={(5,0):x,(6,1):x,(7,2):x,(8,3):1}
    r={(3,8):1}
    inc={(j,i):1 for i,j in enumerate([0,1,2,4,5,6,7])}
    pr={(j,i):v for (i,j),v in inc.items()}
    assert mul(pr,inc)==diag(7)
    assert plus(mul(inc,pr),mul(dg,r),mul(r,dg))==diag(9)
    U0={(0,1):1,(1,3):1,(3,2):x,(5,6):1,(6,8):x,(8,7):1,(4,4):x}
    V0=mul(U0,U0)
    assert mul(dg,U0)==mul(U0,dg)
    d,U,V=[mul(pr,m,inc) for m in [dg,U0,V0]]
    W=mul(pr,sub(mul(V0,r,U0),mul(U0,r,V0)),inc)
    comm=sub(mul(U,V),mul(V,U))
    assert comm and W and plus(mul(d,W),mul(W,d))==comm
    moments=[]
    for i,j in product(range(5),repeat=2):
        t=tr(mul(power(U,i,7),power(V,j,7)),fdeg)
        assert t==pow(x,i+2*j,mod)
        if t:moments.append([i,j,t])
    tests=bad=post=0
    for u,v in product((1,2,4,7),repeat=2):
        A,B=sub(scale(u,diag(7)),U),sub(scale(v,diag(7)),V)
        A0,B0=sub(scale(u,diag(9)),U0),sub(scale(v,diag(9)),V0)
        Z=kron(top,W,7,7)
        du,dv=kron(c1,diag(7),7,7),kron(c2,diag(7),7,7)
        a,b=kron(c1,A,7,7),kron(c2,B,7,7)
        D=plus(kron(sign,d,7,7),a,b,Z)
        assert not mul(D,D)
        bad+=bool(mul(sub(D,Z),sub(D,Z)))
        N=plus(kron(c1,A0,9,9),kron(c2,B0,9,9))
        D0=plus(kron(sign,dg,9,9),N)
        R,I=kron(sign,r,9,9),kron(diag(4),inc,9,7)
        Q=mul(R,N)
        J=plus(I,scale(-1,mul(Q,I)),mul(Q,Q,I))
        assert mul(D0,J)==mul(J,D)
        assert not mul(D0,D0)
        ua,vb=inv(u,U),inv(v,V)
        hs=[]
        for H,g in [(kron(e1,ua,7,7),b),(kron(e2,vb,7,7),a)]:
            h=sub(H,mul(H,plus(g,Z),H))
            post+=plus(mul(H,D),mul(D,H))!=diag(28)
            assert plus(mul(h,D),mul(D,h))==diag(28)
            hs.append(h)
        h,k=hs
        actual=tr(sub(mul(h,du,k,dv),mul(h,dv,k,du)),degs)
        expected=sum(s*pow(u,-i-1,mod)*pow(v,-j-1,mod) for i,j,s in moments)
        assert actual==2*expected%mod==2*tr(mul(ua,vb),fdeg)%mod
        tests+=1
    assert tests==bad and post>0
    return dict(tests=tests,homotopy_faults=post,missing_W=bad,moments=moments)


def charts(d):
    p=d-2
    basis=[[int(i==j)for j in range(p)]for i in range(p)]
    zero=[0]*p
    pairs=list(combinations(range(p),2))
    charts=[(zero,zero)]+[(a,zero)for a in basis]+[(zero,b)for b in basis]+[(basis[i],basis[j])for i,j in pairs]
    mat=[[1]+c+v+[c[i]*v[j]-v[i]*c[j]for i,j in pairs]for c,v in charts]
    n=d*(d-1)//2
    assert len(mat)==n and all(len(r)==n for r in mat)
    assert all(mat[i][i]==1 and not any(mat[i][i+1:]) for i in range(n))
    assert all(not a[-1]for a in mat[:-1]) and mat[-1][-1]
    return [d,n,n-1]


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(transfer=test(),directions=[charts(4),charts(16)])
    target=Path(__file__).resolve().parent/'receipts/274_local_residue.json'
    target.parent.mkdir(exist_ok=True)
    target.write_text(json.dumps(out,indent=2)+'\n')
    print('274 passed',out)

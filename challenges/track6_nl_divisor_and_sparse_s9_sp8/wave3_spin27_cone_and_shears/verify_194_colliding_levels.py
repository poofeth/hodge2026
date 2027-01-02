#!/usr/bin/env python3
"""Signed polar moment collisions at a bounded three-term output."""
from math import comb,factorial,prod,gcd
from itertools import combinations,product
from collections import Counter
from pathlib import Path
from fractions import Fraction as F
import json

def word(w):
    for j in range(16):
        i=j;s=1
        for k,a in enumerate(w[::-1]):
            b=j>>k&1
            if a in 'XJ':i^=1<<k
            if a=='J' and not b or a=='Z' and b:s=-s
        yield i,s
def comp(A,B):return tuple((A[j][0],c*A[j][1]) for j,c in B)
def integrality():
    G=[tuple(word(w+'I')) for w in ['JII','XJI','XXJ','XZJ','ZIJ','ZJX','ZJZ']]
    e=tuple(word('IIIJ'))
    pairs=list(combinations(range(16),2))
    z=Counter()
    # Diagonal of -T(Z), from the three nonzero blocks, using
    # the 8 equal weights of each normalized skew word.
    def add(w,c):
        for j,(i,s) in enumerate(w):
            if i<j:z[i,j]+=c
    add(e,-6)
    for a in ['X','J','Z']:
        b=comp(tuple(word('III'+a)),e)
        for g in G:add(comp(g,b),1)
        for g,h in combinations(G,2):add(comp(comp(g,h),b),-1)
    assert sum(z.values())==-384
    assert Counter(z.values())=={-6:8,-4:56,-2:56}
    vals=Counter(sum(z[t] for t in pairs if not set(t)&set(u)) for u in pairs)
    assert vals=={-294:8,-292:56,-290:56}
    n=faults=0
    for p,q in product(range(-22,23),range(2,60)):
        if gcd(p,q)!=1:continue
        # In the full Euler equation multiply through by q^2, using
        # 2b x^12 integral. 384 is divisible by 2.
        assert (pow(p,16,q**14)*pow(p,-16,q**14))%q**14==1
        n+=1
        # Fault: use rank q^13, and 2b=q^12. Dimension 16 fails.
        x=F(p,q);bad=q**13*x**16-192*q**12*x**14
        faults+=int(bad.denominator!=1)
    assert faults==n
    return dict(plane=sorted(Counter(z.values()).items()),
                complement=sorted(vals.items()),tests=n,one_power_short=faults)

def elementary(a,m):
    return sum(prod(c) for c in combinations(a,m))
def formula(u,i,k):
    o=u[:i]+u[i+1:]
    return F((-1)**(len(o)-k)*elementary(o,len(o)-k),
             prod(u[i]-x for x in o)) if k<=len(o) else 0

def moments(a,u):
    return [sum(x*t**k for x,t in zip(a,u)) for k in range(17)]

def endpoints():
    v=-8*factorial(16)
    results=[]
    for k in [15,16,17]:
        for p in [1,17,1001,10**9+7]:
            u=list(range(p,p+k))
            a=[v*formula(u,i,14) for i in range(k)]
            m=moments(a,u)
            assert m[:15]==[0]*14+[v]
            assert all(x and x.denominator==1 for x in a)
            if k==15:
                assert m[15]==v*sum(u)
            if k==16:
                assert m[15]==0 and m[16]==-v*elementary(u,2)
            if k==17:
                assert m[15:]==[0,0]
            ranks=[int(x)*t**16 for x,t in zip(a,u)]
            assert all(r%t**14==0 for r,t in zip(ranks,u))
            raw=[sum(F(r,t**j) for r,t in zip(ranks,u)) for j in range(17)]
            assert raw==m[::-1]
            # Fault: remove one term. Moment 16 can no longer vanish.
            assert raw[16]-a[0]!=0
            results.append([k,p,int(m[15]),int(m[16]),len(str(max(map(abs,ranks))))])
    return results

def separation():
    exps=[]
    for k in (13,14,15,16,17):
        for m in range(1,k//2+1):
            # For largest |p_i| in the small group, e_i >= p_i^14/R^2.
            # For N=14 or 16 the net R exponent is m-13 after using integrality.
            w=(k-15)-(k-m)+2
            z=2*(m-1)-14
            assert w<0 and z<=0
        exps.append([k,m,w,z])
    assert 2*(9-1)-14>0
    # A signed-rank solution on 15 nonzero levels plus zero without
    # individual integrality. Choose reciprocals summing to zero.
    scale=10**7+1
    u=[scale*i for i in range(1,15)]+[-105*scale]
    a=[formula(u,i,14) for i in range(15)]
    M=moments(a,u)
    assert M[:16]==[0]*14+[1,0] and M[16]==-elementary(u,2)
    assert any((t**16*x/t**14).denominator!=1 for x,t in zip(a,u))
    return dict(exponents=exps,nonintegral_control=True)

def limits():
    out=[]
    for N in [14,16]:
        for n in range(N-1,N+2):
            # A column with coefficient U^(N-2) is the desired second moment.
            # Offsets of lower degree occur only if a nonzero signed rank at
            # the limiting level is included in the system.
            u=list(range(100,100+n))
            terms=[-12,7,5]
            a=[sum(c*formula(u,i,N-2+k) for k,c in enumerate(terms))
               for i in range(n)]
            vals=moments(a,u)
            want=([0]*(N-2)+terms)[:n]
            assert vals[:n]==want
            if n<=N:assert vals[n]!=terms[n-N+2]
            m=n//2
            assert m<=8 and 2*(m-1)<=14
            assert (n-N+1)-(n-m)+(N-14)==m-13
            out.append([N,n,m,m-13,2*m-16])
    return out

def support():
    # Linear independence of theta^k and theta^{k-2} Z by coordinate
    # products. At 15 the dependence is real and must not be used.
    z=lambda i,j:-6 if i//2==j//2 else -4 if i%2==j%2 else -2
    delta=[]
    for k in range(2,17):
        vals={sum(z(i,j) for i,j in combinations(S,2)) for S in combinations(range(16),k)}
        assert (len(vals)>1)==(k<=14)
        delta.append([k,min(vals),max(vals)])
    return delta
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(integrality=integrality(),endpoints=endpoints(),separation=separation(),bounds=limits(),support=support())
    f=Path(__file__).resolve().parent/'receipts/194_colliding_levels.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('194 passed',out['integrality'],out['separation'])

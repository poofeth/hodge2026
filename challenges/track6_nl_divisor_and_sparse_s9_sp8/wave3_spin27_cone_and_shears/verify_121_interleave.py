#!/usr/bin/env python3
"""Exact virtual rank d+1 compression and its polar polynomial."""
from collections import defaultdict
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent


def signed_terms(d,s,collapse=False):
    # List (exponent, kind, rank, target/source sign).
    p=d+s
    q=d+2*s-1
    m=2**d-1
    h=2*m+1
    w=p+h+s
    rows=[(0,'-',s,-1)]
    for i in range(1,h+1):
        rows.append((-i,'+',s,1 if i.bit_count()%2 else -1))
    for j in range(1,q+1):
        b=(2*w+1)*(m*q+j)
        if collapse:b=(2*w+1)*(m*q+1)
        if j<=p:
            rows.append((j,'L',1,1))
            off=j
        else:
            off=h+j-p
            rows.append((-off,'L',1,-1))
        for t in range(1,m+1):
            sign=1 if t.bit_count()%2==0 else -1
            lo=-t*b if j<=p else -t*b-off
            rows.extend([(lo+off,'L',1,sign),(lo,'L',1,-sign)])
    return sorted(rows,reverse=True)


def validate(rows,d,s):
    assert len({a for a,k,r,z in rows})==len(rows)
    x=0
    tot=[0,0]
    worst=None
    for a,k,r,z in rows:
        assert z in [1,-1]
        tot[int(z<0)]+=r
        x+=z*r
        if z<0:
            assert x>=d
            worst=min(x,worst) if worst is not None else x
    assert x==d+1 and worst==d
    # Check separate Laurent sums via power moments, equivalent in Q[X,X^-1]
    # to divisibility by (1-X)^(d+1), and also check integral binomial division.
    grouped=defaultdict(list)
    for a,k,r,z in rows:grouped[k].append((a,z))
    def binomial(a,n):
        b=1
        for j in range(1,n+1):
            b,v=divmod(b*(a-j+1),j)
            assert v==0
        return b
    for k,n in [('+',1),('-',-1),('L',d+1)]:
        assert sum(z for a,z in grouped[k])==n
        for u in range(1,d+1):
            assert sum(z*a**u for a,z in grouped[k])==0
            assert sum(z*binomial(a,u) for a,z in grouped[k])==0
    p=d+s;q=d+2*s-1
    r=2**d*s+(2**d-1)*q
    assert tot==[r+p,r+s-1]
    return dict(d=d,s=s,terms=len(rows),target=tot[0],source=tot[1],
                rank=x,min_codimension=worst+1,top=rows[0][0],bottom=rows[-1][0])


def changes():
    d,s=4,3
    r=signed_terms(d,s)
    cases=[]
    a,k,n,z=r[-1]
    # Moving the very last exponent leaves every prefix dimension unchanged.
    move=r[:-1]+[(a-1,k,n,z)]
    # Swap the signs of the first pair following the initial decline.
    # Also force too few high targets in a kernel-vector test.
    i=next(t for t,x in enumerate(r) if x[1]=='-')
    fewer=list(r)
    fewer[i]=(fewer[i][0],'-',s+1,-1)
    # Dropping one line from the top rank and the first negative block.
    j=next(t for t,x in enumerate(r) if x[1]=='L' and x[0]<0)
    short=[x for t,x in enumerate(r) if t not in (0,j)]
    for name,rows in [('moved_degree',move),('prefix',fewer),('short',short),
                      ('overlap',signed_terms(d,s,True)),('reversed',r[::-1])]:
        try:validate(rows,d,s)
        except AssertionError:cases.append(name)
        else:raise AssertionError(name)
    return cases


def symbolic(d,s):
    p=d+s;q=d+2*s-1;m=2**d-1
    h=2*m+1;w=p+h+s
    def loc(i,k):
        return (2*w+1)*(m*q+i)*k
    # Separation within each row of the multiplication table and between rows.
    assert loc(1,1)-w>h+s
    assert loc(2,1)-loc(1,1)>2*w
    assert loc(1,m)-loc(q,m-1)>2*w
    # Powers through d vanish for each product of d+1 differences.
    fac=[1]+[0]*d
    for i in range(d+1):
        a=(2**i)*(h+s)
        fac=[-sum(comb(j,k)*fac[k]*a**(j-k) for k in range(j)) for j in range(d+1)]
        assert all(fac[l]==0 for l in range(min(d+1,i+1)))
        if i+1==d:assert fac[-1]!=0
    assert not any(fac)
    rr=2**d*s+m*q
    return dict(d=d,s=s,rank=d+1,target=rr+p,source=rr+s-1,first_prefix=p-s,
                top=p,pairs=m*q)


def polynomial():
    def rr(r,b,t,x):
        return sum((-1)**j*comb(12,j)*(r*(x-j*t)**16-384*b*(x-j*t)**14) for j in range(13))
    # Coefficients of exp(x*theta)*(1-exp(-t*theta))^12 up to index 16
    # from a separate product of power series.
    tests=0
    for r,b,t in [(5,1,3),(5,2,10),(5,7,25),(17,11,12)]:
        y=[1]+[0]*16
        for i in range(12):
            y=[-sum(comb(k,j)*y[j]*(-t)**(k-j) for j in range(k)) for k in range(17)]
        for x in range(-8,9):
            calc=lambda k:sum(comb(k,j)*y[j]*x**(k-j) for j in range(k+1))
            assert r*calc(16)-384*b*calc(14)==rr(r,b,t,x)
            tests+=1
    prim=-F(8,5)*factorial(16)/factorial(14)
    assert prim==-384
    return dict(tests=tests,primitive_term=int(prim),example=[rr(5,1,3,x) for x in range(6)])


def main():
    cases=[validate(signed_terms(d,s),d,s) for d,s in [(3,1),(4,1),(4,3),(4,17),(4,48),(5,2),(7,1)]]
    for row in cases:
        z=symbolic(row['d'],row['s'])
        assert all(z[key]==row[key] for key in ('d','s','target','source','rank','top'))
    out=dict(expanded=cases,symbolic=[symbolic(16,s) for s in (1,17,291)],faults=changes(),
             polynomial=polynomial())
    p=HERE/'receipts/121_interleave.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,indent=2)+'\n')
    print('121 passed',out['expanded'][3],out['symbolic'][0],out['faults'])


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    main()

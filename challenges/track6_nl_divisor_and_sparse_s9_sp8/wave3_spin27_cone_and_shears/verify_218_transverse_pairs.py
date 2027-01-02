#!/usr/bin/env python3
"""Pair contraction, exterior separation, and effective twist bounds."""
from itertools import combinations,product
from pathlib import Path
import json

def contraction():
    n=16
    D=list(range(2,n+2))
    E=[[i+j+1+300*int(i==j)for j in range(n)]for i in range(n)]
    m=sum(E[i][i]for i in range(n))
    count=0
    for i,j in product(range(n),repeat=2):
        # Partial trace of the polarized exterior square.
        a=sum((D[i]*int(i==j)*E[k][k]+D[k]*E[i][j]
               -D[i]*int(i==k)*E[k][j]-E[i][k]*D[k]*int(k==j))for k in range(n))
        b=(sum(D)-D[i]-D[j])*E[i][j]+m*D[i]*int(i==j)
        assert a==b
        if i!=j:
            assert a and sum(D)-D[i]-D[j]>0
            count+=1
    # Semidefinite example with the omitted coefficient exactly zero.
    d=[1,3]+[0]*14
    assert sum(d)-d[0]-d[1]==0
    symp=[[(-1)**(i%2)*int(i^1==j)for j in range(n)]for i in range(n)]
    assert all(sum(symp[i][k]*symp[k][j]for k in range(n))==-int(i==j)for i,j in product(range(n),repeat=2))
    return dict(nonzero=count,simple_rank=n,diagonal_rank=2)
def exterior():
    data=[]
    for p in (2,14):
        # A (p+1)-test on the tangent plus one velocity slot in dimension p+3.
        w=set(range(p))
        m=p+3
        tests=[]
        for r in (1,2):
            second=set(range(r,p+r))
            shared=[s for s in combinations(range(m),p+1)if w.issubset(s)and second.issubset(s)]
            tests.append(len(shared))
        assert tests==[1,0]
        data.append([p,*tests])
    return data
def bounds():
    rows=[]
    for p in (2,14):
        cnt=0
        for b in ([1],[2,4],[1,8,5,4,2],[1]*9,[50,12,37,2,1,1,2,9,4]):
            u=sum(b);M=2*u+2*(p+1);C=3+4*u+3*M;l=1+u+(p+1)*C
            assert l-p+1==(10*p+11)*u+3*(p+1)+6*(p+1)**2+2-p
            assert l-M>1+2*u
            for i in range(len(b)):
                assert l-p>b[i]
                for j in range(1,p+1):
                    assert l-b[i]-(j+1)*(3+4*b[i]+3*M)>0
                others=set(range(len(b)))-{i}
                for k in range(min(len(others),p//2)+1):
                    for J in combinations(others,k):
                        cost=2*sum(b[j]+1 for j in J)+sum(b[j]for j in others-set(J))+2*(p+1-2*k)
                        assert cost<=M
                        cnt+=1
        rows.append(dict(p=p,linear=10*p+11,constant=3*(p+1)+6*(p+1)**2+2-p,incidences=cnt))
    return rows
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(contraction=contraction(),separation=exterior(),bounds=bounds())
    f=Path(__file__).resolve().parent/'receipts/218_transverse_pairs.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('218 passed',out)

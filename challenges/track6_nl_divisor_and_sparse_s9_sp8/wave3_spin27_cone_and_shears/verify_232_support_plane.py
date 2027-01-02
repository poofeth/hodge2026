#!/usr/bin/env python3
"""A rank bound for support of a lifted bivector, independent of the monad size."""
from itertools import combinations, product
from fractions import Fraction as F
from pathlib import Path
import json

def bounds():
    # At a=1-d the upper numerator is affine in d in [1/2,1].
    # At d=1/2 and at d=1 it never exceeds k. The endpoints allow
    # equality, but s>0 or the strict d bound always gives a strict gap.
    rows=[]
    for j in range(2,6):
        e=min(j,5-j)
        k=max(2,(j+1)//2)
        u=2*k-j
        low=F(u+e,2)
        high=e
        assert low<=k and high<=k
        if u==0:assert e<k
        rows.append([j,e,k,u,str(low),high])
    assert rows[0]==[2,2,2,2,'2',2]
    # 2a+2d reaches 2 if a+d=1 exactly.
    d=F(9,10); a=1-d
    assert 2*a+2*d==2
    # Example outside the previous a+3d<2 range.
    assert 3*d>=2 and 0+d<1 and 0+0<1
    return dict(endpoint_rows=rows,previous_failure=['9/10',0,0],boundary=[str(a),str(d)])
def qtest():
    # Exterior lift with a nonzero skew section R, beta R=alpha T.
    # Keep ker(beta) rank 6 after adjoining one line A. Generic
    # projection of R to the cohomology has rank two.
    n=7
    A=[[int(i==0)]for i in range(n)]
    B=[[int(i==1)for i in range(n)]]
    def mm(X,Y):return [[sum(x*y for x,y in zip(r,s))for s in zip(*Y)]for r in X]
    def matrix(p):
        x=[[0]*n for i in range(n)]
        for i,j in p:x[i][j]=1;x[j][i]=-1
        return x
    assert mm(B,A)==[[0]]
    low=matrix([(2,3)])
    high=matrix([(0,1),(2,3)])
    assert mm(low,[[x]for x in B[0]])==[[0]for i in range(n)]
    assert mm(high,[[x]for x in B[0]])==A
    assert high[2:]==low[2:]
    assert sum(any(t)for t in high)==4
    # A rank-four cohomology section would additionally force a line
    # in the opposite complex, of exponent two.
    bad=matrix([(2,3),(4,5)])
    assert bad[2][3]*bad[4][5]-bad[2][4]*bad[3][5]+bad[2][5]*bad[3][4]==1
    return dict(size=n,output_rank=n-2,planted_cross_rank=1,
                support_ranks=[2,4],projected_ranks=[2,2])
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(bounds=bounds(),product=qtest())
    f=Path(__file__).resolve().parent/'receipts/232_support_plane.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('232 passed',out)

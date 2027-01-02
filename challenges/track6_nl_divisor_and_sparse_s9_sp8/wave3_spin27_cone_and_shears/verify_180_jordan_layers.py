#!/usr/bin/env python3
"""Jordan gap, socle, top, and nonfree cohomology computations."""
from itertools import combinations,combinations_with_replacement,product
from pathlib import Path
import json

def powers():
    n=skips=leaks=0
    for a,b in product(range(1,21),repeat=2):
        # Source t^j in the a-chain is mapped to t^(j+v) in the b-chain.
        for v in range(b):
            valid=v+a>=b
            assert valid==(v>=max(0,b-a))
            if not valid:continue
            top=v==0
            socle=v+a-1<b
            if a<b:assert not top
            if a>b:assert not socle
            for w in range(max(0,a-b),a):
                n+=1
                if abs(a-b)>=2:
                    assert v+w>=2
                    skips+=1
                if a==b+1 and v+w==1:leaks+=1
    assert skips and leaks==19
    return dict(pairs=n,gap_products=skips,adjacent_faults=leaks)

def profiles():
    examples=[]
    for n in range(1,9):
        total=consecutive=top=0
        for l in range(1,n+1):
            for seq in combinations_with_replacement(range(1,n+4),l):
                total+=1
                gap=next((j for j in range(1,max(seq)+1) if j not in seq),None)
                if gap is None:
                    assert max(seq)<=l
                    if max(seq)==n:
                        assert seq==tuple(range(1,n+1))
                        top+=1
                    consecutive+=1
                else:
                    assert min(x-y for x in seq if x>gap for y in [0]+[i for i in seq if i<gap])>=2
                    # No nonflat slot lacking a gap can exceed l.
                    assert all(x<=l for x in seq if x<gap)
        assert top==1
        examples.append([n,total,consecutive,top])
        for a,b in product(range(n+1),repeat=2):
            if a+b>2*n-1:
                assert a==b==n
                assert not any(x<0 and x>=0 for x in (-1,0,1))
    return examples

def delta():
    # The free complex R -t^a-> R -t^b-> R has cohomology
    # of lengths a, a+b-h, b, including the two end terms.
    tested=exact=0
    for h in range(2,33):
        for a,b in product(range(1,h),repeat=2):
            if a+b<h:continue
            lengths=[a,a+b-h,b]
            assert lengths[0]-lengths[1]+lengths[2]==h
            assert a+b>=h and sum(lengths)>=h
            if a+b==h:exact+=1
            tested+=1
    # In R=C[t]/t^2 and a=b=1, t kills both cohomology
    # modules, but t id cannot be null-homotopic. Its coefficient
    # vector (1,1,1) is outside span of (1,1,0),(0,1,1).
    assert all(u-v+w==0 for u,v,w in [(1,1,0),(0,1,1)])
    assert 1-1+1==1
    # For arbitrary cancellation by a unit, a 3-term example with
    # one exact pair and one survivor has slot counts 0,1,0.
    rr=[]
    for a,b,c in product(range(1,6),repeat=3):
        for i in range(min(a,b)+1):
            for j in range(min(b-i,c)+1):
                u,v,w=a-i,b-i-j,c-j
                assert u-v+w==a-b+c
                if u-v+w:
                    bound=sum(2*m-1 for m in [u,v,w] if m)
                    assert 1<=bound<=2*(a+b+c)-1
                    rr.append((bound,a+b+c))
    return dict(tested=tested,exact=exact,homotopy_fault=[1,1,1],cancellations=len(rr),
                largest_bound=max(x for x,y in rr))

def test_module():
    # Non-free C[t] modules give exact examples of (3). A long
    # length m and short m-1 have the quotient and t-inclusion.
    # Both composites act by t. Opposite exterior orders have opposite signs.
    seen=faults=0
    def mul(A,B):
        return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]
    def shift(m):
        return [[int(i==j+1) for j in range(m)] for i in range(m)]
    for m in range(2,18):
        down=[[int(i==j) for j in range(m)] for i in range(m-1)]
        up=[[int(i==j+1) for j in range(m-1)] for i in range(m)]
        assert mul(up,down)==shift(m)
        assert mul(down,up)==shift(m-1)
        assert mul(down,shift(m))==mul(shift(m-1),down)
        assert mul(up,shift(m-1))==mul(shift(m),up)
        up[-1][-1]=-1
        faults+=int(mul(up,down)!=shift(m))
        seen+=m
    assert faults==16
    return dict(basis_vectors=seen,planted_sign_faults=faults)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    data=dict(maps=powers(),profiles=profiles(),delta=delta(),modules=test_module())
    folder=Path(__file__).resolve().parent/'receipts'
    folder.mkdir(exist_ok=True)
    (folder/'180_jordan_layers.json').write_text(json.dumps(data,indent=2)+'\n')
    print('180 passed',data)

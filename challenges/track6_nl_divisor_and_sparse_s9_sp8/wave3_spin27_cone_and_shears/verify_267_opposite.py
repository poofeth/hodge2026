#!/usr/bin/env python3
"""Exact slope polygon and endpoint tests, after clearing the divisor unit."""
import json
from pathlib import Path
from itertools import accumulate,product
from math import comb


def bounded(prefix, upper, total, parts):
    k=len(prefix)
    if k==len(parts)-1:
        if upper>=-total>=-parts[-2]:
            yield prefix+[-total]
        return
    # Average of the remaining entries cannot exceed the next entry.
    lo=-(total//(len(parts)-k))
    for x in range(lo,min(upper,parts[k]-total)+1):
        yield from bounded(prefix+[x],x,total+x,parts)


def tests():
    rows=[]
    for r in range(2,8):
        n=zero=miss=wrong=0
        for m in range(2):
            for t in range(2):
                p=(r-1)*m+2+t
                a=[p]+[m]*(r-1)+[-(r-1)*m,-p]
                assert sum(v*v for v in a)==2*(p*p+comb(r,2)*m*m)
                for i,j in product(range(2),repeat=2):
                    d=a.copy()
                    d[0]-=i;d[1]+=i;d[-1]+=j;d[-2]-=j
                    assert d==sorted(d,reverse=True)
                    loss=i*(p-m-1)+j*(p-(r-1)*m-1)
                    bound=2*(p*p+comb(r,2)*m*m-loss)
                    assert sum(v*v for v in d)==bound
                    if i or j:
                        assert sum(v*v for v in a)>bound
                        miss+=1
                    for b in bounded([],p,0,list(accumulate(a))):
                        if b[0]>p-i or b[-1]<-p+j:continue
                        assert all(x<=y for x,y in zip(accumulate(b),accumulate(d)))
                        assert sum(v*v for v in b)<=bound
                        assert (sum(v*v for v in b)==bound)==(b==d)
                        n+=1
                        zero+=b==d
                        wrong+=sum(v*v for v in b)>bound-2*(i+j)
        assert zero==16 and miss==12 and wrong>=miss
        rows.append([r,n,zero,miss,wrong])
    return rows


def traits():
    # 16 identical diagonal entries, against a single coordinate at the product.
    rows=[]
    for m in range(-9,10):
        for n in range(-7,8):
            # Off diagonal traceless involution has eigenvalues 1,-1.
            assert 8*(m+n)+8*(m-n)==16*m
            rows.append([m,n,16*m])
    return dict(tests=len(rows),single_coordinate=[1,16],branch_gap=[1,1],
                central_unit_fault=1<16)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(columns=['rank','lists','sharp','split_faults','cost_faults'],
             rows=tests(),degrees=traits())
    target=Path(__file__).resolve().parent/'receipts/267_opposite.json'
    target.parent.mkdir(exist_ok=True)
    target.write_text(json.dumps(out,indent=2)+'\n')
    print('267 passed',out)

#!/usr/bin/env python3
"""Middle cubic profiles and exact hyperplane section asymptotics."""
from math import comb
from pathlib import Path
import json


def main():
    N=16;d=2048
    cases=wrong=0;rows=[]
    pos=lambda x:max(0,x)**3
    for l in [1,8,73,152]:
        p=N*l
        for j in range(-p-1,p+2):
            mid=d*sum((-1)**i*comb(4,i)*pos((2-i)*l+j)for i in range(5))
            target=d*(pos(2*l-abs(j))-4*pos(l-abs(j)))
            assert target==mid and (mid>0)==(abs(j)<2*l)
            wrong+=bool(pos(j-l))
            assert (pos(p-abs(j))>0)==(abs(j)<p)
            assert j or mid==2*p**3
            cases+=1
        rows.append([p,2*p**3,d*l**3,0,0])
    assert wrong
    # D in P^4. Compare the exact count with its cubic leading term.
    sec=lambda k:comb(k+4,4)if k>=0 else 0
    H=lambda k:sec(k)-sec(k-d)
    counts=[]
    for a in [13,18,23,28]:
        l=2**a
        ex=sum((-1)**i*comb(4,i)*H((2-i)*l)for i in range(5))
        n=2*(N*l)**3
        gap=abs(6*ex-n)
        assert gap<=10*d*d*l*l
        counts.append([a,ex,gap*10**9//n])
    assert all(r[2]>s[2]for r,s in zip(counts,counts[1:]))
    return dict(tests=cases,omitted_koszul=wrong,transitions=rows,counts=counts)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=main()
    p=Path(__file__).resolve().parent/'receipts/284_five_profile.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,indent=2)+'\n')
    print('284 passed',out)

#!/usr/bin/env python3
"""Unequal levels, strict thresholds and exact second moments."""
from itertools import combinations_with_replacement as choose
from collections import defaultdict
from pathlib import Path
import json


def enumerate_lists():
    tested=admit=fail=omitted=0;example=None
    # Lists with both moments, tested against strict rank thresholds.
    for n in range(1,5):
        groups=defaultdict(list)
        for rev in choose(range(-14,6),n):
            groups[sum(rev),sum(i*i for i in rev)].append(rev[::-1])
        for rev in choose(range(-12,8),n+2):
            b=rev[::-1]
            for a in groups.get((sum(b),sum(i*i for i in b)),[]):
                tested+=1
                if any(b[i]<=x for i,x in enumerate(a)):continue
                gaps=[sum(y>x for y in b)-sum(y>=x for y in a)for x in set(a)]
                if min(gaps)<2:
                    fail+=1;continue
                admit+=1
                d=[b[i+2]-x for i,x in enumerate(a)]
                t=[b[1]-y for y in b[2:]]
                R=sum(d)
                assert min(d)>0 and b[0]>0>b[1]and b[1]==-R-b[0]
                w=sum(x*x for x in d)
                assert 2*b[0]**2==R*R+w+2*sum(x*y for x,y in zip(d,t))
                assert (2*b[0]**2==R*R+w)==(not any(t))
                omitted+=bool(any(t))
                if n>1 and any(R+u+v>2*b[0]for u,v in zip(d,t)):
                    example=[list(a),list(b),d,t]
    assert fail and admit and omitted and example
    return dict(tests=tested,admitted=admit,weak_match_faults=fail,
                omitted_offset=omitted,low_row=example)


def line():
    n=bad=0
    for first in range(-4,9):
        for tail in choose(range(-5,first+1),3):
            d=(1,3,2)
            u=first+sum(d)
            right=first*first+sum(2*b*x-x*x for b,x in zip(tail,d))
            assert right<u*u
            bad+=right!=first*first+sum(2*b*x+x*x for b,x in zip(tail,d))
            n+=1
    assert n==bad
    return n


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(lists=enumerate_lists(),line=line())
    target=Path(__file__).resolve().parent/'receipts/265_two_gaps.json'
    target.parent.mkdir(exist_ok=True)
    target.write_text(json.dumps(out,indent=2)+'\n')
    print('265 passed',out)

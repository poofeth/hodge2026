#!/usr/bin/env python3
"""One positive plane law, actually partitioned into squares along each axis."""
from collections import Counter,defaultdict
from itertools import combinations,product
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent
W=[(s<<2)|c for s in range(128) if s.bit_count()%2==0 for c in range(4)]
WEIGHT={(1,0,6,1):6,(0,0,6,2):2,(1,1,3,3):1,(0,1,5,2):1}


def b(x,y):
    return (((x&y)>>2).bit_count()+int(bool(x&3 and y&3 and (x&3)!=(y&3))))%2


def q(x):
    return ((x>>2).bit_count()//2+bool(x&3))%2


def a(x,j):
    return q(x)^(x>>(j+2)&1)


def grade(x):
    return (0,2,3,1)[(x>>2).bit_count()//2]


def layers(k):
    if k==0:return [(0,)]
    out=[]
    for L in layers(k-1):
        for x in W:
            if x<=L[-1] or any(b(t,x) for t in L):continue
            D=tuple(sorted(t^x for t in L))
            if D[0]==x:out.append(L+D)
    return out


def dual(L,S):
    return [t for t in S if all(b(t,z)==q(z) for z in L)]


def qs(L,j):
    return tuple(z for z in L if not a(z,j))


def grpname(n):
    return ''.join(str(i) for i in n)


def regroup(weights,j,wrong=False):
    counted=Counter()
    parts=defaultdict(list)
    fixed=0
    for L,m in weights.items():
        R=qs(L,j)
        if R==L:
            fixed+=m
            counted[L]+=m
        else:
            assert len(R)==4
            x=next(t for t in L if t not in R)
            parts[R].append((x,L))
    types=Counter()
    mismatches=0
    pairs=0
    for R,T in parts.items():
        v=T[0][0]
        signs=[i==v or bool(b(i,v)) for i,L in T]
        sides=[[],[]]
        for (x,L),side in zip(T,signs,strict=True):
            sides[side].extend([L]*weights[L])
        if len(sides[0])!=len(sides[1]):
            mismatches+=1
            continue
        types[str(sorted([sorted(weights[t] for i,t in T if (i==v or bool(b(i,v)))==f)
                          for f in (False,True)]))]+=1
        for L,H in zip(*sides,strict=True):
            counted[L]+=1
            counted[H]+=1
            u=next(i for i in L if i not in R)
            w=next(i for i in H if i not in R)
            assert not b(u,w) and a(u,j)==a(w,j)==1
            assert qs(L,j)==qs(H,j)==R and L!=H
            # In K=<R,u,w>, coordinates on R and the last two signs.
            # L fixes the first sign, H fixes the second. The antilinear
            # period operator interchanges the two opposite corners.
            assert set(L)&set(H)==set(R)
            assert len(set(L)|{z^w for z in L})==16
            assert not a(u^w,j)
            pairs+=1
    if wrong:
        assert mismatches>0
        return mismatches
    assert not mismatches and counted==weights
    assert fixed+2*pairs==sum(weights.values())
    return dict(fixed_planes=8*fixed,squares=4*pairs,active_groups=len(parts),
                weight_pairs={s:v for s,v in sorted(types.items())})


def normal_model():
    # A square of eigenspaces in four dimensions.
    perm=(3,2,1,0)
    horiz=[(0,1),(2,3)]
    vert=[(0,2),(1,3)]
    orbs=[(0,3),(1,2)]
    assert {tuple(sorted(t)) for t in product(*orbs)}==set(horiz+vert)
    assert all({perm[x] for x in t}==set(t) for t in orbs)
    assert all(len(set(t)&set(u))==1 for t,u in product(horiz,vert))
    bad=[(0,3),(1,2)]
    assert set(bad)!=set(vert)
    # Taking the two fixed planes would repeat eigenspaces and give a
    # different exterior-square operator even though its total degree agrees.
    assert set(horiz+bad)!=set(horiz+vert)


def main():
    assert len(W)==256
    assert all(q(x^y)==q(x)^q(y)^b(x,y) for x,y in product(W,repeat=2))
    assert all(any(b(x,y) for y in W) for x in W[1:])
    S=[x for x in W if q(x)==0]
    assert [sum(grade(x)==i for x in S) for i in range(4)]==[1,21,63,35]
    data=layers(3)
    assert len(data)==len(set(data))==11475
    weights={}
    freq=Counter()
    axes=Counter()
    support={}
    for L in data:
        z=dual(L,S)
        assert len(z)==8
        h=Counter(grade(x) for x in z)
        name=tuple(h[i] for i in range(4))
        if name in WEIGHT:
            m=WEIGHT[name]
            weights[L]=m
            support[L]=name
            freq[grpname(name)]+=1
            axes.update({x:m for x in z})
    assert freq=={'1061':210,'0062':1260,'1133':315,'0152':1890}
    assert len(weights)==3675 and sum(weights.values())==5985
    assert all(axes[x]==[1575,105,525,315][grade(x)] for x in S)
    assert sum(axes.values())==47880
    normal_model()
    rows=[regroup(weights,j) for j in range(7)]
    assert all(s==rows[0] for s in rows)
    # Positive weights giving the other extreme are insufficient here.
    # A law at zero grade one has to withstand its own matching test.
    sparse={L:(3 if v[0] else 1) for L,v in support.items() if not v[1]}
    issues=[regroup(sparse,j,True) for j in range(7)]
    bad=weights.copy()
    key=next(L for L in weights if len(qs(L,0))==4)
    bad[key]+=1
    assert regroup(bad,0,True)==1
    # The first proposed accidental common partition would have to group
    # each active L identically for all moving axes. Record the actual
    # numbers of distinct nonzero characters on L.
    intersections=Counter()
    for L,m in weights.items():
        act={qs(L,j) for j in range(7)}-{L}
        intersections[grpname(support[L]),len(act)]+=1
    assert min(t[1] for t in intersections)>=3
    r=dict(total_isotropic=len(data),selected=len(weights),plane_copies=8*sum(weights.values()),
           types=dict(sorted(freq.items())),mass={grpname(u):m for u,m in WEIGHT.items()},
           diagonal=[1575,105,525,315],axis_count=len(rows),each_axis=rows[0],
           moving_character_counts={f'{s} has {i}':v for (s,i),v in sorted(intersections.items())},
           faults=dict(one_mass_mismatched_groups=1,zero_grade_one_mismatched_groups=issues))
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/90_regroup.json').write_text(json.dumps(r,indent=2)+'\n')
    print(r)


if __name__=='__main__':
    main()

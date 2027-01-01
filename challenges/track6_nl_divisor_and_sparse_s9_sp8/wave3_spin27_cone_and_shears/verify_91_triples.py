#!/usr/bin/env python3
"""Two integral partitions of Pauli planes for each of 35 coordinate triples."""
from collections import Counter
from itertools import combinations
from math import factorial
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent
W=[x for x in range(512) if not (x>>2).bit_count()%2]
# Counts in order of increasing smallest orbit member.
MASS=(
 (24,12,16,12,16,24,16,12,36,18,18,24,20,14,18,14),
 (12,24,8,24,12,20,32,12,18,36,6,6,16,12,0,10))
# Counts in order of first occurrence in the sorted maximal spaces.
BLOCK=(
 (4,12,8,4,4,8,0,4,10,4,6,6,4,6,0,6,2,18,10,6,6,8,4,4,12,0,4,12,6,6,0,14,10,6,6,8,6,6,4,6,4,8,0,4,5,3,9,5,5,7,5,5,9),
 (8,0,4,8,8,4,12,8,2,8,6,0,2,0,6,2,6,0,8,12,12,0,4,4,6,18,14,6,12,2,8,4,8,12,12,10,12,2,4,3,5,1,9,5,3,5,9,13,4,2,4,4,0))
DUP=2*factorial(7)**2


def q(x):
    return ((x>>2).bit_count()//2+bool(x&3))%2


def grade(x):
    return (0,2,3,1)[(x>>2).bit_count()//2]


def restrictions(K,axes):
    h=tuple(K[1<<r] for r in range(4))
    a=[sum((q(x)^(x>>(j+2)&1))<<i for i,x in enumerate(h)) for j in axes]
    D={0}
    for v in a:D|={s^v for s in D}
    return D


def spaces():
    qv={x:q(x) for x in W}
    good={x:{y for y in W if qv[x^y]==qv[x]^qv[y]} for x in W}
    records=[(0,)]
    for j in range(4):
        larger=[]
        for t in records:
            for x in W:
                if x<=t[-1] or not good[x].issuperset(t):continue
                D=tuple(sorted(x^s for s in t))
                if D[0]==x:larger.append(t+D)
        if j==2: planes=larger
        records=larger
    return planes,sorted(records)


def adjacent(x,i):
    if i==-2:return (x&~3)+(0,2,3,1)[x&3]
    if i==-1:return (x&~3)+(0,2,1,3)[x&3]
    return x^(3<<(i+2)) if x>>(i+2)&3 in (1,2) else x


def orbits(planes,count):
    steps=[{x:adjacent(x,i) for x in W} for i in range(-2,6) if i!=count-1]
    groups=[]
    index={}
    for L in planes:
        if L in index:continue
        z=[L]
        i=len(groups)
        index[L]=i
        for H in z:
            for p in steps:
                t=tuple(sorted(p[x] for x in H))
                if t not in index:
                    z.append(t)
                    index[t]=i
        groups.append(z)
    assert len(index)==len(planes)
    return groups,index


def kernels(K):
    assert all(K[1<<j]^K[t]==K[t^(1<<j)] for j in range(4) for t in range(16))
    return [tuple(K[t] for t in range(16) if not (t&r).bit_count()%2) for r in range(16)]


def partitions(Ks,orb):
    keys={}
    parts=[]
    for K in Ks:
        L=kernels(K)
        D=restrictions(K,(0,1,2))
        rest=set(range(1,16))
        while rest:
            x=min(rest)
            diffs={z^x for z in D}-{0}
            assert diffs and diffs<=rest
            rest-=diffs
            group=tuple(L[r] for r in sorted(diffs))
            key=tuple(sorted(orb[t] for t in group))
            n=keys.setdefault(key,len(keys))
            h=len(D)
            assert h in [2,4,8]
            same=x in D
            assert len(group)==h-int(same)
            k=factorial(h-1)**2*(2 if same else 1)
            assert DUP%k==0
            parts.append((n,group,h,same))
    return keys,parts


def law(which,planes,allorb,parts):
    w={L:MASS[which][allorb[L]] for L in planes}
    seen=Counter()
    hist=Counter()
    grid=Counter()
    for i,g,h,same in parts:
        r=BLOCK[which][i]
        if not r:continue
        k=factorial(h-1)**2*(1+same)
        curves=(16//h)//(1 if same else 2)
        for t in g:seen[t]+=r
        hist[f'h{h}_'+('one_coset' if same else 'two_cosets')]+=r*curves
        grid[h]+=r*curves*(DUP//k)*h*(h-1 if same else h)*factorial(h-1)**2
    assert all(seen[L]==w[L] for L in planes)
    assert sum(grid.values())==8*DUP*sum(w.values())
    # Check all 120 eigenvalues from the actual list, including the
    # axes with small and large weights individually.
    S=[x for x in W if not q(x)]
    orth={x:{z for z in W if not q(x^z)} for x in S}
    count={v:sum(n for L,n in w.items() if orth[v].issuperset(L)) for v in S}
    d=(12960,13410)[which]
    u=(135,-135)[which]
    assert all(count[v]==d+u*(48,-8,8,0)[grade(v)] for v in S)
    assert sum(count.values())==8*sum(w.values())
    # Swap one fixed-cardinality group for another with the same number of
    # coordinates. Total mass survives but the per-plane certificate fails.
    a=next(g for i,g,h,s in parts if len(g)==8 and BLOCK[which][i])
    b=next(g for i,g,h,s in parts if len(g)==8 and set(a).isdisjoint(g))
    fail=seen.copy()
    fail.subtract(a);fail.update(b)
    assert sum(fail.values())==sum(w.values()) and all(s>=0 for s in fail.values())
    mismatch=sum(fail[t]!=n for t,n in w.items())
    assert mismatch==16
    return dict(weights=MASS[which],by_coordinate_space=BLOCK[which],sum_weights=sum(w.values()),
                distinct_eigenspaces=8*sum(x>0 for x in w.values()),unit_planes=8*sum(w.values()),
                rank=sum(grid.values()),spectral=[d+u*t for t in (48,-8,8,0)],
                primitive_coefficient=u//5,blocks=dict(sorted(hist.items())),
                ranked_by_dimension=dict(sorted(grid.items())),fault_changed_labels=mismatch)


def main():
    planes,Ks=spaces()
    assert len(planes)==11475 and len(Ks)==2295
    allgroups,allorb=orbits(planes,7)
    groups,orb=orbits(planes,3)
    assert len(allgroups)==16 and len(groups)==93
    assert all(len({allorb[L] for L in group})==1 for group in groups)
    keys,parts=partitions(Ks,orb)
    assert len(keys)==53==len(BLOCK[0])==len(BLOCK[1])
    runs=[law(i,planes,allorb,parts) for i in range(2)]
    # Verify transport to all 35 triples on the binary labels and on
    # the restricted antiunitary characters.
    n=0
    for J in combinations(range(7),3):
        p=list(J)+[i for i in range(7) if i not in J]
        f={x:(x&3)+sum(((x>>(l+2))&1)<<(p[l]+2) for l in range(7)) for x in W}
        assert set(f.values())==set(W)
        assert all(q(x)==q(f[x]) and all(((f[x]>>(p[i]+2))&1)==((x>>(i+2))&1) for i in range(7)) for x in W)
        assert all(allorb[tuple(sorted(f[x] for x in L))]==allorb[L] for L in planes)
        n+=1
    assert n==35
    result=dict(triples=n,spaces=[len(planes),len(Ks)],orbits=[16,93,53],block_groups=len(parts),
                common_rank_multiple=DUP,positive=runs[0],negative=runs[1])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/91_triples.json').write_text(json.dumps(result,indent=2)+'\n')
    for z in runs:print(z['unit_planes'],z['spectral'],z['rank'],z['blocks'])


if __name__=='__main__':
    main()

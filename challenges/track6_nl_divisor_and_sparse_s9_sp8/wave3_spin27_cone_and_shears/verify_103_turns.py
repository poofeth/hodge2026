#!/usr/bin/env python3
"""Exact Wave 2r flag graph and the partition of arrows by admissible turns."""
import json
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd, lcm
from operator import itemgetter, mul
from pathlib import Path
from array import array

ROOT=Path(__file__).resolve().parent
R=range(8)
V=[(1,1,1,1,0,0,0,0),(1,-1,0,0,1,-1,0,0),
   (0,0,1,-1,0,0,1,-1),(1,1,-1,-1,1,1,-1,-1),
   (-2,1,-2,-2,0,1,-1,1),(-1,0,2,-1,0,0,2,-2),
   (0,0,-2,0,0,1,2,-1),(-1,0,0,-1,1,1,1,-1),
   (1,0,0,2,-2,-1,-2,0),(1,0,2,-2,0,1,1,2),
   (-2,-1,0,2,-2,-2,2,2),(2,1,-2,1,-1,-1,-2,-2)]
H51="""0123 018b 023 0234 0237 024 0245 034 04 048 0489 049
078 08 08b 123 1239 1245 138b 145 18b 237 239 239b 245 34 346
36 367a 368 368b 37 379 37a 38b 39 39b 45 456 4568 46 468 67a
67ab 78 789 79 79a 7a 7ab 8b""".split()
F45=[
 ("36",(0,0,0,1,1,0,0,0),(1,-1,0,0,0,0,0,0)),
 ("46",(1,2,0,0,0,0,0,0),(0,0,1,0,0,2,0,0)),
 ("78",(0,1,0,0,0,0,0,0),(0,0,1,0,0,0,0,0)),
 ("79",(0,1,0,0,0,-1,1,0),(0,0,1,0,-1,0,0,-1))]


def dot(x,y):return sum(map(mul,x,y))
def mm(x,y):
    z=list(zip(*y))
    return tuple(tuple(dot(a,b) for b in z) for a in x)
def transpose(x):return tuple(zip(*x))
def plus(x,y):return tuple(tuple(a+b for a,b in zip(r,s)) for r,s in zip(x,y))
def times(t,x):return tuple(tuple(t*a for a in r) for r in x)
def word(w):
    x=((1,),)
    for s in w:
        y={'I':((1,0),(0,1)),'X':((0,1),(1,0)),
           'Z':((1,0),(0,-1)),'J':((0,1),(-1,0))}[s]
        x=tuple(tuple(a*b for a in r for b in t) for r in x for t in y)
    return x


NAMES=[''.join(s) for s in product('IXJZ',repeat=3) if s.count('J')%2==0]
AXES=list(map(word,NAMES))
I=AXES[0]
C=list(map(word,('XII','ZII','JJI','JXJ','JZJ')))
P=C[3]


def ext(x):
    return x+tuple(~i for i in reversed(x))


def group():
    # Each normalized conjugation is a signed permutation on the 36 axes.
    # Negative output i is encoded by ~i = -i-1.
    h=list(map(word,('IIJ','IJX','IJZ')))
    s=[plus(I,mm(x,y)) for x,y in combinations(C,2)]
    raw=h+C+[plus(plus(I,h[0]),plus(h[1],h[2]))]+[mm(s[0],b) for b in s[1:]]
    raw.extend(plus(I,mm(C[i],C[j])) for i,j in combinations((0,1,2,4),2))
    gens=[]
    for g in raw:
        t=transpose(g)
        d=dot(g[0],g[0])
        assert mm(g,t)==times(d,I)
        if mm(mm(g,P),t) not in (times(d,P),times(-d,P)):continue
        words={times(a*d,x):(i if a==1 else ~i) for i,x in enumerate(AXES) for a in [1,-1]}
        # Output i is the coefficient of g^t W_i g / d in the initial slope.
        z=tuple(words[mm(mm(t,x),g)] for x in AXES)
        assert len({max(a,~a) for a in z})==36
        gens.append(itemgetter(*z))
    table=[tuple(range(36))]
    idx={table[0]:0}
    for x in table:
        z=ext(x)
        for f in gens:
            y=f(z)
            if y not in idx:
                idx[y]=len(table)
                table.append(y)
    assert len(idx)==4608
    return table, idx


def features(rows):
    # Reflection S=2 P_U-I. Record tr(S W)/8 with one positive denominator.
    b=[]
    for u in rows:
        v=tuple(u)
        for w in b:
            a=dot(v,w)
            d=dot(w,w)
            v=tuple(d*x-a*y for x,y in zip(v,w))
            g=gcd(*v)
            assert g
            v=tuple(x//g for x in v)
        b.append(v)
    x=[sum(Q(dot(v,tuple(dot(r,v) for r in w)),4*dot(v,v)) for v in b)-(k==0)
       for k,w in enumerate(AXES)]
    d=lcm(*(z.denominator for z in x))
    nums=tuple(int(z*d) for z in x)
    assert dot(nums,nums)==d*d and 4*nums[0]==(len(rows)-4)*d
    return nums,d


def seeds():
    for k in (2,3,4):
        for s in combinations(R,k):
            yield 'B8_'+''.join(map(str,s)),[I[j] for j in s]
    for s in H51:yield 'DG_'+s,[V[int(j,16)] for j in s]
    for s,u,v in F45:
        b=[V[int(j)] for j in s]
        assert dot(u,v)==0 and dot(u,u)==dot(v,v)
        assert all(dot(x,y)==0 for x in b for y in [u,v])
        a=next(t for t in H51 if len(t)==3 and set(s)<set(t))
        w=V[int(next(iter(set(a)-set(s))),16)]
        for tag,x in zip(['1','2','p','m'],[u,v,tuple(i+j for i,j in zip(u,v)),tuple(j-i for i,j in zip(u,v))]):
            yield 'F45_'+tag+'_'+s,b+[x]
        yield 'F45_top_'+s,b+[u,v]
        yield 'F45_glue_'+s,b+[w,u]


def make_orbits(g):
    perms=[itemgetter(*x) for x in g]
    seen=set(); reps=[]; where=[]; data=[]; tables=[]; dims=[]
    for nm,rows in seeds():
        x,d=features(rows)
        # Deduplicate under both the 4608 projective elements and complementation.
        if (x,d) in seen:continue
        i=len(reps)
        k=len(rows)
        val=x+tuple(-j for j in reversed(x))
        pos=[p(val) for p in perms]
        neg=[tuple(-a for a in y) for y in pos]
        keyset=set(pos+neg)
        for other in seeds_raw:
            if other[1]==d and other[0] in keyset:seen.add(other)
        ids={}
        tab=[]
        raw=[]
        for j,y in enumerate(pos+neg):
            if y not in ids:
                ids[y]=len(dims)
                dims.append(k if j<len(g) else 8-k)
                where.append(i)
                if j<len(g):raw.append((j,y))
            tab.append(ids[y])
        tables.append(tab)
        reps.append((nm,k,x,d,len(ids)))
        data.append(raw)
    assert len(reps)==86 and len(dims)==668036 and set(dims)==set(range(2,7))
    return reps,where,data,tables,dims


seeds_raw=set(features(v) for n,v in seeds())


def incidences(reps,data):
    # 36-bit lanes. Evaluate all odd representatives at once.
    # Top bit is set on every lane before subtracting one, so a cleared
    # bit marks exactly a zero difference and no borrow crosses lanes.
    odd=[i for i,(_,k,_,_,_) in enumerate(reps) if k==3]
    m=max(d for _,_,_,d,_ in reps)
    assert 7*m*m<1<<35
    units=[1<<(36*i) for i in range(len(odd))]
    ones=sum(units)
    hi=ones<<35
    col=[4*dot(units,[reps[i][2][k] for i in odd]) for k in range(36)]
    den=3*dot(units,[reps[i][3] for i in odd])
    rc={}
    for j,(_,l,_,e,_) in enumerate(reps):
        if l not in (2,4):continue
        test=[(hi-den*e,0,1)]
        if l==4:test.append((hi+den*e,4608,-1))
        for h,y in data[j]:
            z=dot(col,y)
            for shift,a,sgn in test:
                bits=hi & ~(((z+shift)|hi)-ones)
                while bits:
                    u=bits.bit_length()-1
                    bits^=1<<u
                    i=odd[u//36]
                    assert 4*dot(reps[i][2],y)==sgn*3*reps[i][3]*e
                    rc.setdefault((i,j),[]).append(h+a)
    return rc


def graph(g,idx,reps,where,data,tables,dims):
    # Odd-even bipartition. Odd representatives all have dimension three.
    # The dot test tr(S T)=6 is equivalent to inclusion for adjacent dimensions.
    m=len(g)
    pos=[itemgetter(*x) for x in g]
    adj=[[] for _ in dims]
    edges=[]
    for (i,j),matches in incidences(reps,data).items():
        # Complete the edge orbits by products of signed permutations.
        ss=set()
        for a in matches:
            if (tables[i][0],tables[j][a]) in ss:continue
            op=ext(g[a%m])
            b=m*(a//m)
            for p,z in enumerate(pos):
                q=idx[z(op)]
                for r,s in [(p,q+b),(p+m,q+m-b)]:
                    u,v=tables[i][r],tables[j][s]
                    if (u,v) in ss:continue
                    ss.add((u,v))
                    assert abs(dims[u]-dims[v])==1
                    no=len(edges)
                    adj[u].append((v,no));adj[v].append((u,no))
                    edges.append((u,v))
    assert len(edges)==962304 and min(map(len,adj))==2
    return adj,edges


def partition(adj,edges):
    parent=array('i',range(len(edges)))
    def root(i):
        while i!=parent[i]:
            parent[i]=parent[parent[i]]
            i=parent[i]
        return i
    def union(i,j):
        a,b=root(i),root(j)
        if a!=b:parent[a]=b
    counts=Counter()
    for u,ls in enumerate(adj):
        d={}
        for v,i in ls:
            for w,j in adj[v]:
                if w<=u:continue
                if w in d:
                    a,b,c=d[w]
                    union(a,b);union(a,i);union(a,j)
                    d[w]=a,b,c+1
                else:d[w]=i,j,1
        counts.update(z[2] for z in d.values())
    return [root(i) for i in range(len(edges))],counts


def cube_fault():
    def cube(omit):
        ed=[(u,u^(1<<j)) for u in range(8) for j in range(3) if u<(u^(1<<j)) and u not in omit and (u^(1<<j)) not in omit]
        a=[[] for _ in range(8)]
        for i,(u,v) in enumerate(ed):a[u].append((v,i));a[v].append((u,i))
        return partition(a,ed)
    t,c=cube(set())
    assert len(set(t))==1 and c=={2:12}
    u,f=cube({0,7})
    assert len(set(u))==6 and f=={1:6}


def main():
    cube_fault()
    g,idx=group()
    reps,where,data,tables,dims=make_orbits(g)
    adj,edges=graph(g,idx,reps,where,data,tables,dims)
    parts,c=partition(adj,edges)
    assert c[1]==1235328
    sizes=Counter(parts)
    verts=Counter()
    for a in adj:verts.update({parts[i] for _,i in a})
    counts=Counter((verts[k],n) for k,n in sizes.items())
    assert dict(c)=={1:1235328,2:533760,4:39168}
    assert counts=={(2,1):219648,(4,4):46080,(6,7):18432,
                    (8,11):36864,(6020,23808):1}
    big=max(sizes,key=sizes.get)
    rows=[]
    stars=[]
    for i,((name,k,x,d,n),t) in enumerate(zip(reps,tables)):
        a=adj[t[0]]
        variations=sorted({(verts[parts[e]],sizes[parts[e]]) for _,e in a})
        y=sum(parts[e]==big for _,e in a)
        rows.append(dict(name=name,size=n,degree=len(a),types=variations,large_degree=y))
        # A canonical group index for each neighbor, including complement sign.
        stars.append(sorted((where[v],tables[where[v]].index(v),int(parts[e]==big)) for v,e in a))
    keep=[r['name'] for r in rows if r['large_degree']]
    assert len(keep)==13 and keep[-1]=='DG_0123' and all(z.startswith('B8_') for z in keep[:-1])
    assert sum(r['size'] for r in rows if r['large_degree'])==6020
    assert sum(r['size']*r['large_degree'] for r in rows)==2*23808
    div=sum(len(set(parts[e] for _,e in a))>1 for a in adj)
    out=dict(group=len(g),paired_orbits=len(rows),vertices=len(dims),edges=len(edges),
             levels=dict(sorted(Counter(dims).items())),pairs=dict(sorted(c.items())),
             edge_components=len(verts),vertices_in_multiple_components=div,
             counts=[[v,e,n] for (v,e),n in sorted(counts.items())],
             largest_orbits=keep,orbits=rows,star_codes=stars,
             controls=dict(cube_components=1,opposite_deletions_components=6))
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/103_turns.json').write_text(json.dumps(out,indent=2)+'\n')
    print('components',len(verts),counts,'split vertices',div)


if __name__=='__main__':main()

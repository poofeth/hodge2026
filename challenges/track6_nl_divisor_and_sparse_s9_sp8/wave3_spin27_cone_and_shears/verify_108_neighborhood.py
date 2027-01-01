#!/usr/bin/env python3
"""The transverse linear map at two rational branches, including intermediate offsets."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent


def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def mul(a,b):return tuple(a*x for x in b)
def det(a):return a[0]*a[2]-a[1]*a[1]
def proj(a,b):
    d=a*a+b*b
    return Q(a*a,d),Q(a*b,d),Q(b*b,d)


def rank(rows):
    piv={}
    for r in rows:
        a=list(r)
        for i in range(len(a)):
            if not a[i]:continue
            if i not in piv:
                piv[i]=[Q(x,a[i]) for x in a]
                break
            a=[x-a[i]*y for x,y in zip(a,piv[i])]
    return len(piv)


def build():
    # Offset order is start < two incomparable interiors < terminal.
    I=(1,0,1);O=(0,0,0)
    off=[I,O];cl=[0,3]
    arcs=[]
    for group,v in enumerate([(3,4),(5,12)],1):
        h={(0,0):0,(2,2):1}
        w=proj(*v)
        for i,j in product(range(3),repeat=2):
            if (i,j) in h:continue
            h[i,j]=len(off)
            off.append(add(mul((1,2+group,0)[i],w),mul((1,5+group,0)[j],sub(I,w))))
            cl.append(group)
        for i,j in h:
            if i<2:arcs.append((h[i,j],h[i+1,j]))
            if j<2:arcs.append((h[i,j],h[i,j+1]))
    def allowed(s,t):
        return cl[s]==cl[t] or cl[s]==0 or cl[t]==3
    assert len(set(off))==len(off)==16
    assert all(det(sub(off[s],off[t]))!=0 for s,t in product(range(16),repeat=2)
               if cl[s]==1 and cl[t]==2)
    assert all(allowed(s,t) and det(sub(off[s],off[t]))==0 for s,t in arcs)
    indices=list(product(range(16),range(2),range(2)))
    slopes=[add(off[k],(i,0,j)) for k,i,j in indices]
    ops={}
    for u,(a,i,j) in enumerate(indices):
        for v,(b,r,s) in enumerate(indices):
            if ((a,b) in arcs and (i,j)==(r,s)) or (a==b and (i!=r)+(j!=s)==1):
                d=sub(slopes[v],slopes[u])
                ops.setdefault(d,set()).add((v,u))
    def forbidden(v,u):return not allowed(indices[u][0],indices[v][0])
    return indices,slopes,ops,forbidden


def main():
    pts,slopes,ops,forbid=build()
    H=range(len(pts))
    arrows=[];zeros=[]
    for v,u in product(H,repeat=2):
        if not forbid(v,u):continue
        d=sub(slopes[v],slopes[u])
        if not any(d):zeros.append((v,u))
        elif not det(d):arrows.append((d,v,u))
    m=len(arrows)
    # Exterior commutation for each independent pair of ratios.
    def coords(v,u,X):
        for a,b in X:
            if b==v and forbid(a,u):yield (a,u),1
            if a==u and forbid(v,b):yield (v,b),-1
    constraints={}
    for k,(r,v,u) in enumerate(arrows):
        for t,X in ops.items():
            if det(add(r,t))==0:continue
            for (i,j),b in coords(v,u,X):
                eq=(min(r,t),max(r,t),i,j)
                constraints.setdefault(eq,[0]*m)[k]+=b*(1 if r<t else -1)
    # Commuting each degree-zero coefficient with the fixed arrow matrices.
    gauge=[]
    for v,u in zeros:
        a=[0]*m
        for t,X in ops.items():
            for (i,j),b in coords(v,u,X):
                a[arrows.index((t,i,j))]+=b
        gauge.append(a)
    assert all(sum(x*y for x,y in zip(row,col))==0 for row in constraints.values() for col in gauge)
    assert m-rank(constraints.values())==rank(gauge)>0
    # On zero slope change, a loop has two coordinates in each of
    # the two elliptic groups. Test one group, the other is identical.
    mix={}
    for k,(v,u) in enumerate(zeros):
        for t,X in ops.items():
            a,b,c=t
            normal=(-b,a) if a else (1,0)
            for (i,j),w in coords(v,u,X):
                row=mix.setdefault((t,i,j),[0]*(2*len(zeros)))
                row[2*k]+=w*normal[0];row[2*k+1]+=w*normal[1]
    assert rank(mix.values())==2*len(zeros)
    def cluster(i):
        k=pts[i][0]
        return 0 if k<2 else 1+int(k>=9)
    internal=[r for (x,y,i,j),r in constraints.items() if not(cluster(i)*cluster(j)==2)]
    fake=m-rank(internal)
    assert fake>rank(gauge)
    # Plant one actual terminal-to-first predecessor, identical spectators.
    bad=next(k for k,(t,i,j) in enumerate(arrows) if pts[j][0]==1 and pts[i][0]>=2 and pts[i][1:]==pts[j][1:])
    badrows=sum(r[bad]!=0 for r in constraints.values())
    assert badrows>0
    out=dict(offsets=16,indices=len(pts),assigned_ratios=len(ops),zero_grade_entries=len(zeros),
             cross_cluster_coefficients=m,transverse_rank=rank(constraints.values()),
             transverse_nullity=m-rank(constraints.values()),gauge_rank=rank(gauge),
             loop_rank_per_elliptic_group=rank(mix.values()),without_cross_equations_nullity=fake,
             planted_terminal_entry_bad_rows=badrows)
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/108_neighborhood.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out)


if __name__=='__main__':main()

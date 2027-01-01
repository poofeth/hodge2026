#!/usr/bin/env python3
"""A one-component flag example and the matrix separation at a pole."""
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent
J=range(8)


def e(j,n=8):
    return tuple(int(i==j) for i in range(n))


def add(x,y,c=1):
    assert len(x)==len(y)
    return tuple(a+c*b for a,b in zip(x,y))


def dot(x,y):
    assert len(x)==len(y)
    return sum(u*v for u,v in zip(x,y))


def matadd(x,y,c=1):
    return tuple(add(a,b,c) for a,b in zip(x,y))


def tr(x):
    return tuple(zip(*x))


def mm(x,y):
    return tuple(tuple(dot(u,v) for v in tr(y)) for u in x)


def sc(a,x):
    return tuple(tuple(a*v for v in u) for u in x)


def rank(x):
    a=[list(map(Q,row)) for row in x]
    if not a:return 0
    r=0
    for j in range(len(a[0])):
        i=next((k for k in range(r,len(a)) if a[k][j]),None)
        if i is None:continue
        a[i],a[r]=a[r],a[i]
        d=a[r][j]
        a[r]=[v/d for v in a[r]]
        for i in range(r+1,len(a)):
            a[i]=list(add(a[i],a[r],-a[i][j]))
        r+=1
    return r


def comps(ids,links):
    comp={x:i for i,x in enumerate(ids)}
    for a,b in links:
        i,j=comp[a],comp[b]
        comp={v:i if k==j else k for v,k in comp.items()}
    return sorted(sorted(x for x,k in comp.items() if k==i) for i in set(comp.values()))


def matrix(U):
    assert all(dot(a,b)==0 for a,b in combinations(U,2))
    return tuple(tuple(sum(Q(2*a[i]*a[j],dot(a,a)) for a in U)-int(i==j)
                       for j in J) for i in J)


def flag_sample(cross):
    P=matrix([e(i) for i in range(4)])
    base=[e(1),e(2)]
    Z=base+[e(3)]
    fl={'L':base,'Z':Z}
    steps=[e(0)]+[add(e(0),e(j)) for j in range(4,8)]
    regular=['R'+str(i) for i in range(5)]
    for i,x in enumerate(steps):
        fl[regular[i]]=Z+[x]
        fl['C'+str(i)]=base+[x]
    for i in range(1,cross+1):
        fl['P'+str(i)]=Z+[e(0),e(i+3)]
    s={name:matrix(b) for name,b in fl.items()}
    adj={v:set() for v in fl}
    edges=[]
    for v,w in combinations(fl,2):
        if rank(matadd(s[v],s[w],-1))==1:
            adj[v].add(w);adj[w].add(v)
            edges.append(tuple(sorted([v,w])))
    links=[]
    for v,w in combinations(fl,2):
        common=adj[v]&adj[w]
        if len(common)>=2:
            local=[tuple(sorted((a,b))) for a in [v,w] for b in common]
            links+=list(combinations(local,2))
    parts=comps(edges,links)
    assert len(parts)==1
    assert all(rank(matadd(s[v],P))==8 for v in regular)
    assert adj['Z']==set(regular+['L'])
    assert rank(matadd(s['Z'],P))==7 and rank(matadd(s['L'],P))==6
    row=lambda v:matadd(s[v],s['Z'],-1)[0]
    assert row('L')==(0,)*8
    assert rank([row(v) for v in regular])==5
    # A second middle vertex between distinct regular neighbors is
    # necessarily an upper flag in this example.
    loc=[(v,w) for v,w in combinations(regular,2) if (adj[v]&adj[w])-{'Z'}]
    clusters=comps(regular,loc)
    dims=[rank([row(v) for v in c]) for c in clusters]
    affine=[rank([add(steps[int(v[1])],steps[int(c[0][1])],-1) for v in c]) for c in clusters]
    assert all(d==a+1 for d,a in zip(dims,affine))
    return dict(vertices=len(fl),edges=len(edges),global_edge_components=len(parts),
                all_regular_neighbor_rank=5,links=loc,components=clusters,
                ranks=dims,affine_dimensions=affine,passes_at_Z=min(dims)==5)


def loop_test():
    # Two orthogonal matrix blocks. A word of the loop is needed to
    # obtain the full subspace at the first and second groups.
    a=((1,0,0,0),(0,0,1,0))
    b=((0,1,0,0),(0,0,0,1))
    u=((0,0,0,0),(1,0,0,0),(0,0,0,0),(0,0,1,0))
    z=tuple((0,)*4 for _ in range(4))
    def moment(x):
        return matadd(matadd(mm(tr(a),a),mm(tr(b),b),-1),matadd(mm(x,tr(x)),mm(tr(x),x),-1))
    def detects(x):
        p=tuple(e(j,4) for j in range(4))
        vals=[]
        for n in range(5):
            vals.append([dot(b[j],tr(mm(p,tr(a)))[i]) for i,j in [(0,1),(1,0)]])
            p=mm(p,x)
        return vals
    assert moment(u)==z
    assert rank(list(a)+list(tr(mm(u,tr(a)))))==4
    assert detects(u)==[[0,0]]*5
    # Changing the loop can preserve the moment and both zero-length
    # products while breaking the edge-with-loop equation.
    v=((0,0,0,0),(0,0,1,0),(0,0,0,0),(1,0,0,0))
    assert moment(v)==z and detects(v)[:2]==[[0,0],[1,1]]
    assert moment(sc(2,u))!=z
    return dict(positive_word_tests=detects(u),fault_words=detects(v),
                generated_dimensions=[2,2],wrong_moment_detected=True)


def transfer():
    # Eliminate two Fourier variables in the indicated order; units
    # below omit the last color sign, which squares to one.
    P=matrix([e(i) for i in range(4)])
    Z=[e(1),e(2),e(3)]
    s=matrix(Z+[add(e(0),e(5))])
    I=tuple(e(i) for i in J)
    def inverse(x):
        a=[list(map(Q,u+v)) for u,v in zip(x,I)]
        for j in J:
            i=next(i for i in range(j,8) if a[i][j])
            a[i],a[j]=a[j],a[i]
            d=a[j][j]
            a[j]=[u/d for u in a[j]]
            for i in J:
                if i!=j:a[i]=list(add(a[i],a[j],-a[i][j]))
        return tuple(tuple(u[8:]) for u in a)
    for c,N in [(1,2),(3,7),(5,11)]:
        t=1+Q(1,c*N)
        v=inverse(matadd(s,P,t))
        target=matadd(sc(Q(1,N),P),mm(mm(P,v),P),-Q(1,c*N*N))
        x=sc(c,matadd(s,P))
        # Invert the block for source X and intermediate Y. Test its
        # action on the eight columns coupled to the target.
        y=sc(-1,target)
        z=sc(Q(1,c*N),mm(v,P))
        assert matadd(mm(x,z),y)==sc(0,I)
        assert matadd(z,mm(P,y),-N)==I
        assert matadd(z,mm(P,y),N)!=I
    return 3


def main():
    rows=[flag_sample(i) for i in [0,3,4]]
    assert rows[0]['ranks']==[1]*5
    assert rows[1]['ranks']==[4,1]
    assert [s['passes_at_Z'] for s in rows]==[False,False,True]
    result=dict(flag_tests=rows,loops=loop_test(),block_eliminations=transfer())
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/118_clusters.json').write_text(json.dumps(result,indent=2)+'\n')
    print('118 passed:',[s['ranks'] for s in rows])


if __name__=='__main__':
    main()

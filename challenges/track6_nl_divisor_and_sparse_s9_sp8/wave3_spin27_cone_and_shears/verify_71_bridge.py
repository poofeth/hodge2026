#!/usr/bin/env python3
"""Two-step constraints on translated products sharing one line."""
from collections import Counter
from itertools import combinations, permutations, product
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent


def rays(delta):
    return {k%3 for k,v in enumerate(delta)if v}


def support(x,y):
    return rays([a-b for a,b in zip(x,y)])


def catalogue():
    # The two summands each have three independent factors. Repeat one
    # direction in the first summand, with a different magnitude.
    pts={tuple([0]*9):'O'}
    for dims,start,c in [(6,0,'A'),(3,6,'B')]:
        for values in product((0,1),repeat=dims):
            if not any(values):continue
            v=[0]*9
            for j,w in enumerate(values):
                v[start+j]=(2**((start+j)//3))*w
            pts[tuple(v)]=c
    return list(pts),list(pts.values())


def incidence(pts):
    g=[{} for _ in pts]
    for u,v in combinations(range(len(pts)),2):
        s=support(pts[u],pts[v])
        if len(s)!=1:continue
        k=next(iter(s))
        assert sum(w for j,w in enumerate(pts[u]) if j%3==k)!=sum(
                w for j,w in enumerate(pts[v]) if j%3==k)
        g[u][v]=g[v][u]=k
    return g


def bridge(pts,types,g):
    I={v for v,p in enumerate(pts)if len(rays(p))<=1}
    outside=set(range(len(g)))-I
    tags={v:next(iter(rays(pts[v])))for v in I if v}
    ok=True
    mixed=0
    for u in range(len(g)):
        for v,e in g[u].items():
            if 0 not in (u,v) and types[u]!=types[v]:
                mixed+=1
                ok&=u in I and v in I
            if u in I and v in I:
                ok&=all(e==tags[t]for t in (u,v)if t)
        if u in outside:
            h=set(g[u])&I
            ok&=0 not in h and len({tags[v]for v in h if v})==len(h)
            ok&=all(g[u][v]!=tags[v] for v in h if v)
    return ok,mixed,I,outside,tags


def rewrite(g,I,outside,tags):
    count=Counter()
    for u,v in permutations(tags,2):
        if tags[u]==tags[v]:continue
        assert g[u][0]!=g[0][v]
        assert (set(g[u])&set(g[v]))-{0}<=outside
        count['different_directions_at_common_line']+=1
    for z in outside:
        for u in set(g[z])&I:
            for v in set(g[u])&I:
                assert g[z][u]!=g[u][v]
                alt=(set(g[z])&set(g[v]))-{u}
                if v:
                    assert alt<=outside
                    count['replace_by_later_exterior']+=1
                else:
                    assert alt<=I and all(tags[x]!=tags[u] for x in alt)
                    count['replace_by_different_direction']+=1
            for t in g[u]:
                # A loop commutator involving a covector annihilating
                # tags[u] kills each return through an internal neighbor.
                if t in I:
                    assert g[u][t]==tags[u]
                    count['invisible_return']+=1
                else:
                    count['later_exterior_return']+=1
    # At the common vertex any return has a direction different from
    # at least one of two different outer directions.
    for l,m in permutations(range(3),2):
        for t in tags:
            assert tags[t]!=l or tags[t]!=m
            count['shorter_loop_transition']+=1
    assert all(count.values()) and len(count)==6
    return dict(count)


def zero_channels():
    # Products on independent quotient surfaces are the literal tensor
    # products in degree (1,1). Four arrow labels per crossed surface.
    basis=[tuple(int(k==i) for k in range(4)) for i in range(4)]
    products={tuple(x*y for x in u for y in v) for u,v in product(basis,repeat=2)}
    assert len(products)==16 and all(sum(w)==1 for w in products)
    # A second path restores the ordinary square on two bits.
    vertices=list(product(range(2),repeat=2))
    def amplitudes(a,b,allowed):
        return sum((-1)**int(a[0]!=m[0]) for m in allowed
                   if sum(x!=y for x,y in zip(a,m))==1
                   and sum(x!=y for x,y in zip(b,m))==1)
    assert all(amplitudes(a,b,vertices)==0 for a,b in permutations(vertices,2))
    assert abs(amplitudes((0,0),(1,1),vertices[:-2]+[(1,1)]))==1
    return len(products)


def main():
    pts,types=catalogue()
    g=incidence(pts)
    ok,mixed,I,outside,tags=bridge(pts,types,g)
    assert ok and mixed and any(types[v]=='A'for v in outside)
    counts=rewrite(g,I,outside,tags)
    b=next(v for v in tags if types[v]=='B')
    z=next(v for v in outside if types[v]=='A')
    g[z][b]=g[b][z]=tags[b]
    assert not bridge(pts,types,g)[0]
    del g[z][b],g[b][z]
    t=next(v for v in tags if types[v]=='A'and tags[v]!=tags[b])
    g[t][b]=g[b][t]=tags[b]
    assert not bridge(pts,types,g)[0]
    out=dict(vertices=len(pts),interior=len(outside),groups=sorted(Counter(tags.values()).items()),
        direct_crossing_arrows=mixed,relations=counts,independent_products=zero_channels(),
        rejected=dict(exterior_shortcut=True,different_direction_link=True,one_missing_route=True))
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/71_bridge.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out)


if __name__=='__main__':
    main()

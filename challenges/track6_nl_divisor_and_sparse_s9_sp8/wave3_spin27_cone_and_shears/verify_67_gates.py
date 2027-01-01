#!/usr/bin/env python3
"""Real rotations with an inactive site and recovery by a change of labels."""
from collections import Counter
from itertools import combinations, product
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
r8 = range(8)


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def add(a, b, k=1):
    return [[x + k*y for x, y in zip(u, v)] for u, v in zip(a, b)]


def times(c, a):
    return [[c*x for x in row] for row in a]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def inner(a, b):
    return sum(dot(x, y) for x, y in zip(a, b))


def mm(a, b):
    col = list(zip(*b))
    return [[dot(u, v) for v in col] for u in a]


def tr(a):
    return [list(v) for v in zip(*a)]


def word(s):
    m = [[1]]
    for z in s:
        t = {'I': eye(2), 'X': [[0, 1], [1, 0]], 'Z': [[1, 0], [0, -1]],
             'J': [[0, 1], [-1, 0]]}[z]
        m = [[u*v for u in a for v in b] for a in m for b in t]
    return m


I = eye(8)
REFLECTIONS = [
    [12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12],
    [12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12, 0, 0, 0, 0, -12],
    [12, 0, 0, 0, 0, 12, 0, 0, 0, 0, -12, 0, 0, 0, 0, 12],
    [12, 0, 0, 0, 0, -12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12],
    [6, 6, 6, 6, 6, 6, -6, -6, 6, -6, 6, -6, 6, -6, -6, 6],
    [6, 6, 6, -6, 6, 6, -6, 6, 6, -6, 6, 6, -6, 6, 6, 6],
    [6, 6, -6, 6, 6, 6, 6, -6, -6, 6, 6, 6, 6, -6, 6, 6],
    [6, 6, -6, -6, 6, 6, 6, 6, -6, 6, 6, -6, -6, 6, -6, 6],
    [-12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12],
    [6, -6, 6, 6, -6, 6, 6, 6, 6, 6, 6, -6, 6, 6, -6, 6],
    [6, -6, 6, -6, -6, 6, 6, -6, 6, 6, 6, 6, -6, -6, 6, 6],
    [6, -6, -6, 6, -6, 6, -6, 6, -6, -6, 6, 6, 6, 6, 6, 6],
    [6, -6, -6, -6, -6, 6, -6, -6, -6, -6, 6, -6, -6, -6, -6, 6],
    [-12, 0, 0, 0, 0, -12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12],
    [-12, 0, 0, 0, 0, 4, -8, -8, 0, -8, 4, -8, 0, -8, -8, 4],
    [-12, 0, 0, 0, 0, 4, 8, 8, 0, 8, 4, -8, 0, 8, -8, 4],
    [4, 0, -8, -8, 0, -12, 0, 0, -8, 0, 4, -8, -8, 0, -8, 4],
    [4, 0, 8, 8, 0, -12, 0, 0, 8, 0, 4, -8, 8, 0, -8, 4],
    [-12, 0, 0, 0, 0, 4, -8, 8, 0, -8, 4, 8, 0, 8, 8, 4],
    [-12, 0, 0, 0, 0, 4, 8, -8, 0, 8, 4, 8, 0, -8, 8, 4],
    [4, 0, -8, 8, 0, -12, 0, 0, -8, 0, 4, 8, 8, 0, 8, 4],
    [4, 0, 8, -8, 0, -12, 0, 0, 8, 0, 4, 8, -8, 0, 8, 4],
    [4, -8, -8, 0, -8, 4, -8, 0, -8, -8, 4, 0, 0, 0, 0, -12],
    [0, 0, 0, 12, 0, 0, -12, 0, 0, -12, 0, 0, 12, 0, 0, 0],
    [4, 8, 8, 0, 8, 4, -8, 0, 8, -8, 4, 0, 0, 0, 0, -12],
    [0, 0, -12, 0, 0, 0, 0, -12, -12, 0, 0, 0, 0, -12, 0, 0],
    [4, -8, 0, -8, -8, 4, 0, -8, 0, 0, -12, 0, -8, -8, 0, 4],
    [4, 8, 0, 8, 8, 4, 0, -8, 0, 0, -12, 0, 8, -8, 0, 4],
    [12, 0, 0, 0, 0, 12, 0, 0, 0, 0, -12, 0, 0, 0, 0, -12],
    [4, -8, 0, 8, -8, 4, 0, 8, 0, 0, -12, 0, 8, 8, 0, 4],
    [0, 0, 12, 0, 0, 0, 0, 12, 12, 0, 0, 0, 0, 12, 0, 0],
    [4, 8, 0, -8, 8, 4, 0, 8, 0, 0, -12, 0, -8, 8, 0, 4],
    [0, 0, 0, -12, 0, 0, 12, 0, 0, 12, 0, 0, -12, 0, 0, 0],
    [4, -8, 8, 0, -8, 4, 8, 0, 8, 8, 4, 0, 0, 0, 0, -12],
    [4, 8, -8, 0, 8, 4, 8, 0, -8, 8, 4, 0, 0, 0, 0, -12],
    [-12, 0, 0, 0, 0, -12, 0, 0, 0, 0, 0, -12, 0, 0, -12, 0],
    [-12, 0, 0, 0, 0, -12, 0, 0, 0, 0, 0, 12, 0, 0, 12, 0],
    [-12, 0, 0, 0, 0, 0, -12, 0, 0, -12, 0, 0, 0, 0, 0, -12],
    [-12, 0, 0, 0, 0, 0, 0, -12, 0, 0, -12, 0, 0, -12, 0, 0],
    [-12, 0, 0, 0, 0, 0, 0, 12, 0, 0, -12, 0, 0, 12, 0, 0],
    [-12, 0, 0, 0, 0, 0, 12, 0, 0, 12, 0, 0, 0, 0, 0, -12],
    [0, -12, 0, 0, -12, 0, 0, 0, 0, 0, -12, 0, 0, 0, 0, -12],
    [0, 0, -12, 0, 0, -12, 0, 0, -12, 0, 0, 0, 0, 0, 0, -12],
    [0, 0, 0, -12, 0, -12, 0, 0, 0, 0, -12, 0, -12, 0, 0, 0],
    [0, 0, 0, 12, 0, -12, 0, 0, 0, 0, -12, 0, 12, 0, 0, 0],
    [0, 0, 12, 0, 0, -12, 0, 0, 12, 0, 0, 0, 0, 0, 0, -12],
    [0, 12, 0, 0, 12, 0, 0, 0, 0, 0, -12, 0, 0, 0, 0, -12],
    [-12, 0, 0, 0, 0, -12, 0, 0, 0, 0, -12, 0, 0, 0, 0, -12],
]
T = [[r[j:j+4] for j in range(0,16,4)] for r in REFLECTIONS]
VERT = range(48)
I4=eye(4)
J=word('JII')
R=word('ZII')
H=word('IIJ')
T0=mm(J,H)
axes=[word(s) for s in ('JXI','JZI','JJJ')]
V=[i for i in VERT if any(abs(x)==8 for x in REFLECTIONS[i])]
G=[times(12,I4)+t for t in T]
p=1000000007


def rref(rows):
    d={}
    for row in rows:
        v=[x%p for x in row]
        for i,u in sorted(d.items()):
            k=v[i]
            if k:v=[(a-k*b)%p for a,b in zip(v,u)]
        i=next((j for j,x in enumerate(v) if x),None)
        if i is None:continue
        k=pow(v[i],-1,p)
        v=[(x*k)%p for x in v]
        for j,u in list(d.items()):
            k=u[i]
            if k:d[j]=[(a-k*b)%p for a,b in zip(u,v)]
        d[i]=v
    return d


def ker(rows):
    d=rref(rows)
    return [[-d[i][k]%p if i in d else int(i==k) for i in range(len(rows[0]))]
            for k in range(len(rows[0])) if k not in d]


def det(a):
    """Fraction-free elimination with row exchanges."""
    if not a:
        return 1
    m = [list(v) for v in a]
    n = len(a)
    s = d = 1
    for k in range(n-1):
        i = next((i for i in range(k, n) if m[i][k]), None)
        if i is None:
            return 0
        if i != k:
            m[k], m[i] = m[i], m[k]
            s = -s
        h = m[k][k]
        for i in range(k+1, n):
            for j in range(k+1, n):
                q, rem = divmod(m[i][j]*h - m[i][k]*m[k][j], d)
                assert rem == 0
                m[i][j] = q
        d = h
    return s*m[-1][-1]


def transform(seed):
    q=I
    cs=axes+[mm(x,y) for x,y in combinations(axes,2)]
    for i,x in enumerate(cs):
        q=mm(add(times(i+seed,I),x,(seed*seed+3*i)%13+1),q)
    assert mm(mm(tr(q),J),q)==times(dot(q[0],q[0]),J)
    assert dot(q[0],q[0])%p
    return [mm(tr(g),tr(q)) for g in G]


def comb(x,y,a=1,b=1):
    return [a*t+b*u for t,u in zip(x,y)]


u=[comb(I[k],I[k+4])for k in range(4)]
v=[comb(I[k],I[k+4],-1) for k in range(4)]
gate=[u[2],u[3],u[0],v[0]]
VV=set(V)


def restrictions(seed,a):
    signs=[]
    for j,g in enumerate(transform(seed)):
        # Intersection with the four-space in the last two coordinates.
        r=ker(tr(gate+g))
        assert bool(r)==(det(gate+g)==0)==(j not in VV and inner(T[j],I4)%48==0)
        assert len(r)<=1
        assert not r or j not in VV
        if not r:
            signs.append(())
            continue
        # The last two generators on this gate are u1 and -v1,
        # paired respectively with x_a and 2 y_a on the central site.
        x,y=r[0][2:4]
        assert x or y
        row=comb(I[a],I[a+4],x,-2*y)
        signs.append(tuple(z%p for z in row))
    assert signs[0] and signs[47]
    return signs


def init_kernel():
    zero=[0]*8
    k=[I[b]+zero+zero for b in (2,3)]
    for a in range(2):
        k+=[zero+zero*a+w+zero*(1-a) for w in u[2:]]
        k.append(I[a]+zero*a+u[0]+zero*(1-a))
        k.append([2*x for x in I[4+a]]+zero*a+[-x for x in v[0]]+zero*(1-a))
    assert len(rref(k))==len(k)==10
    def pairing(x,y):
        return sum(mm(mm([x[i:i+8]],J),tr([y[i:i+8]]))[0][0]for i in (0,8,16))
    assert all(not pairing(a,b)for a,b in combinations(k,2))
    cuts={}
    for r in range(1,4):
        for ids in combinations(range(3),r):
            rows=[[z for i,z in enumerate(w) if i//8 not in ids] for w in k]
            d=4*r-len(k)+len(rref(rows))
            assert d==(4 if ids==(1,2)else 2)
            cuts[''.join(str(x)for x in ids)]=d
    return cuts


def check_site(h,graphs,steps,tests,repeat):
    k=4-len(h)
    a=mm(h,J)
    for g,normals in zip(graphs,steps):
        coeff=ker(mm(a,tr(g)))
        assert len(coeff)==k
        vals=[tuple(dot(w,t)%p for t in coeff) for w in normals]
        assert not k or all(any(w)for w in vals)
        tests['directed_steps_at_rank_'+str(k)]+=repeat*len(vals)
        if k==2:
            assert all((a*d-b*c)%p for (a,b),(c,d) in combinations(vals,2))
            tests['pair_independence']+=repeat*len(vals)*(len(vals)-1)//2


def gate_checks(a,seed,opposite,center,steps,tests):
    graphs=transform(seed)
    total=Counter()
    for w,n in Counter(opposite).items():
        base=[I[2],I[3],I[a],I[4+a]]+([w] if w else [])
        for j,c in enumerate(center):
            rel=ker(tr(base+c))
            assert len(rel)==int(bool(w) or (j not in VV and inner(T[j],I4)%48==0))
            if not w and rel:assert det(base+c)==0
            h=[u[2],u[3]]
            if rel:
                x,y=rel[0][2:4]
                assert x or y
                h.append(comb(u[0],v[0],2*x,-y))
            check_site(h,graphs,steps,tests,n)
            total[4-len(h)]+=48*n
    assert sum(total.values())==48**3
    return total


def main():
    cuts=init_kernel()
    a,b=restrictions(2,0),restrictions(7,1)
    center=transform(11)
    steps=[[]for _ in VERT]
    for i,j in combinations(VERT,2):
        delta=add(T[i],T[j],-1)
        if len(rref(delta))==1:
            row=next(v for v in delta if any(v))
            steps[i].append(row)
            steps[j].append(row)
    assert sum(map(len,steps))==288
    tests=Counter()
    histogram=Counter()
    states=Counter()
    for l,r in product(a,b):
        key=tuple(x for x in (l,r) if x)
        states[key]+=1
    for key,times_seen in states.items():
        h=[I[2],I[3]]+list(key)
        assert len(rref(h))==len(h)
        check_site(h,center,steps,tests,times_seen)
        histogram[4-len(h)]+=48*times_seen
    assert set(histogram)=={0,1,2}
    assert sum(histogram.values())==48**3
    assert a[0] and b[0] and all(not a[i] and not b[i]for i in V)
    left=gate_checks(0,2,b,center,steps,tests)
    right=gate_checks(1,7,a,center,steps,tests)
    assert left==right and min(left)>0
    assert sum(v for k,v in tests.items()if k.startswith('directed'))==3*48**2*288
    # At the identity rotation the extreme label contains the two internal constraints.
    unrotated=len(ker(tr(gate+tr(G[0]))))
    assert unrotated==3 and all(x in gate for x in (u[2],u[3]))
    # Replace the coefficient 2 by 1 in a gluing pair.
    wrong=dot(I[0],tr(mm(J,tr([I[4]])))[0])-mm(mm([u[0]],J),tr([v[0]]))[0][0]
    assert wrong==-1
    out=dict(cuts=cuts,coordinates=12,reduced_coordinates=2,tuples=48**3,
        central_rank_counts=sorted(histogram.items()),each_outer_rank_counts=sorted(left.items()),
        step_tests=dict(tests),prime=p,rotation_seeds=[11,2,7],
        rejected=dict(unrotated_intersection=unrotated,bad_gluing_pairing=wrong))
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/67_gates.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out)


if __name__=='__main__':
    main()

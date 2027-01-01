#!/usr/bin/env python3
"""Spin rotations of the six-plane, tangent graph checks and period equations."""
from fractions import Fraction
from itertools import combinations
from math import gcd,comb
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent
D=range(16)


def word(w):
    t = {'I': [[1, 0], [0, 1]], 'X': [[0, 1], [1, 0]],
         'Z': [[1, 0], [0, -1]], 'J': [[0, 1], [-1, 0]]}
    a = [[1]]
    for x in w:
        a = [[r*s for r in u for s in v] for u in a for v in t[x]]
    return a


def times(k, u):
    return [[k*x for x in r] for r in u]


def conj(u):
    return [[x.conjugate() for x in r] for r in u]


def transpose(u):
    return list(map(list, zip(*u)))


def adj(u):
    return transpose(conj(u))


def plus(*mats):
    return [[sum(r) for r in zip(*rows)] for rows in zip(*mats)]


def mm(a, b):
    # Intermediate integer components never exceed 65536.
    cols = list(zip(*b))
    return [[sum(x*y for x, y in zip(i, j)) for j in cols] for i in a]


I = word('IIII')
E = word('IIIJ')
Ep = word('JIII')
G = [word(k+'I') for k in ('JII', 'XJI', 'XXJ', 'XZJ', 'ZIJ', 'ZJX', 'ZJZ')]
Gp = [times(-1j, word('XIII')), Ep] + [times(-1j, word('Z'+k))
                                      for k in ('XII', 'ZII', 'JJI', 'JXJ', 'JZJ')]



def check_transport(t):
    return (mm(t, adj(t)) == times(8, I) and mm(t, Ep) == mm(E, conj(t))
            and all(mm(g, t) == mm(t, h) for g, h in zip(G, Gp)))


def chart():
    t = times(0, I)
    t[0][0] = t[1][8] = 1
    for g, h in zip(G[:6], Gp[:6]):
        t = plus(t, mm(mm(g, t), adj(h)))
    d = gcd(*(int(z) for r in t for x in r for z in [x.real, x.imag]))
    assert d
    t = [[complex(int(x.real)//d, int(x.imag)//d) for x in r] for r in t]
    assert check_transport(t)
    bad = [r[:] for r in t]
    bad[0][0] += 1
    assert not check_transport(bad)
    # The imaginary coefficient of one Clifford letter is essential.
    assert mm(G[0], t) != mm(t, word('XIII'))
    return t


T=[mm(g,E) for g in G]


def linear(mats,c):
    return plus(*(times(k,a) for k,a in zip(c,mats) if k))


def rotation(F,d):
    # F/d is a real orthogonal spin lift, tangent action uses transpose.
    assert mm(F,transpose(F))==times(d*d,I)
    assert mm(mm(F,E),transpose(F))==times(d*d,E)
    cols=[]
    for t in T:
        a=mm(mm(F,t),transpose(F))
        v=[sum(x*y for p,q in zip(a,b) for x,y in zip(p,q)) for b in T]
        assert linear(T,v)==times(16,a)
        cols.append([Fraction(x,16*d*d) for x in v])
    assert mm(cols,transpose(cols))==wordeye(7)
    return cols


def wordeye(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]


def chart_check():
    t=chart()
    # g t = t g', t E' = E bar t. Thus t g' E' t^t = 8 g E.
    Tp=[mm(a,Ep) for a in Gp]
    for i,a in enumerate(Tp):
        assert transpose(a)==a
        assert mm(mm(t,a),transpose(t))==times(8,T[i])
    assert mm(mm(t,Tp[0]),adj(t))!=times(8,T[0])
    assert mm(t,adj(t))==times(8,I)
    assert mm(times((1-1j)/4,t),adj(times((1-1j)/4,t)))==I


def coordinate():
    omitted=[]
    for j in range(7):
        if j==6:
            F,d=I,1
        else:
            x,y=[k for k in range(6) if k!=j][:2]
            F=mm(plus(I,mm(G[6],G[j])),plus(I,mm(G[x],G[y])))
            d=2
        cols=rotation(F,d)
        assert cols[6]==wordeye(7)[j]
        assert {k for c in cols[:6] for k,z in enumerate(c) if z}==set(range(7))-{j}
        omitted.append(j)
    return omitted


def pencil():
    data=[]
    for k in range(5,37):
        F=plus(times(k*k-1,I),times(2*k,mm(G[6],G[0])))
        n=rotation(F,k*k+1)[-1]
        x,y=4*k*(k*k-1),k**4-6*k*k+1
        assert n==[Fraction(x,(k*k+1)**2)]+[0]*5+[Fraction(y,(k*k+1)**2)]
        data.append([x,y])
    assert all(a*d!=b*c for (a,b),(c,d) in combinations(data,2))
    # Coefficients in increasing exponent of z_0 of the product of 32 normals.
    polynomial=[1]
    for x,y in data:
        polynomial=[y*a+x*b for a,b in zip(polynomial+[0],[0]+polynomial)]
    def test(P,x,y):
        return sum(a*y**i*(-x)**(len(P)-1-i) for i,a in enumerate(P))
    assert all(test(polynomial,x,y)==0 for x,y in data)
    polynomial[12]+=1
    assert all(test(polynomial,x,y)!=0 for x,y in data)
    return data


def main():
    chart_check()
    missing=coordinate()
    data=pencil()
    count=[comb(d+6,6) for d in range(7)]
    assert sum(count)==1716
    result=dict(chart_norm_squared=8,omitted=missing,coordinate_equations_below_seven=0,
                coordinate_order_seven=1,pencil_normals=data,
                low_monomials=sum(count),pencil_order_bound=len(data))
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/98_hyperplanes.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result)


if __name__=='__main__':
    main()

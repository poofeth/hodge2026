#!/usr/bin/env python3
"""Audit the two exceptional character coordinates of the D4 pencil."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd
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


def word(s):
    m = [[1]]
    for z in s:
        t = {'I': eye(2), 'X': [[0, 1], [1, 0]], 'Z': [[1, 0], [0, -1]],
             'J': [[0, 1], [-1, 0]]}[z]
        m = [[u*v for u in a for v in b] for a in m for b in t]
    return m


I = eye(8)
C = [word(s) for s in ('XII', 'ZII', 'JJI', 'JXJ', 'JZJ')]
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
P,Q5=C[3:5]
RANKS=[8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 16, 9, 9, 9, 9, 9, 9, 9, 9, 9, 16, 9, 16, 9, 9, 16, 9, 16, 9, 16, 9, 9, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8]
from functools import lru_cache
from fractions import Fraction as Q
from math import prod, factorial as f, comb
from itertools import product
from collections import Counter
cache=lru_cache(None)
def sortedp(*a):return tuple(sorted(a,reverse=True))
@cache
def parts(n,k=16):
 if n==0:return ((),)
 return tuple((j,)+v for j in range(min(k,n),0,-1) for v in parts(n-j,j))
def sym(a):
 return prod(f(k) for k in Counter(a).values())
def split(a):
 v=Counter(a)
 for k in product(*(range(z+1) for z in v.values())):
  b=tuple(i for i,h in zip(v,k) for _ in range(h))
  c=tuple(i for (i,m),h in zip(v.items(),k) for _ in range(m-h))
  yield b,c,prod(comb(h,j) for h,j in zip(v.values(),k))
@cache
def monomial(a):
 if len(a)<=1:return {a:1}
 y=Counter()
 for b,c,h in split(a[1:]):
  t=(-1)**len(b)*f(len(b))*h
  for z,r in monomial(c).items():
   y[sortedp(a[0]+sum(b),*z)]+=t*r
 return y
@cache
def spectral(a):
 if not a:return 1
 k=sum(a)
 y=0
 for b in product(*(range(j+1) for j in a)):
  l=sum(b)
  if not l:continue
  v=f(2*l)//prod(f(2*j) for j in b)
  c=sortedp(*(q-z for q,z in zip(a,b) if q>z))
  y-=8*v*spectral(c)
 assert y%k==0
 return y//k
N=8
@cache
def diff(a,n):
 # matrix (2 d)^n
 if n==0:return {(a,0):1}
 y=Counter()
 for (b,m),weight in diff(a,n-1).items():
  for i,r in enumerate(b):y[b[:i]+b[i+1:],m+r-1]+=weight*2*r
  if m:
   y[b,m-1]+=weight*(m+N)
   for i in range(1,m):y[sortedp(*b,i),m-1-i]+=weight
 return y
@cache
def dr(a,n):
 x=Counter()
 for (b,i),w in diff(a,n).items():
  if i:x[sortedp(*b,i)]+=w
  else:x[b]+=w*N
 return x
@cache
def pair(a,b):
 if a==():return 1
 if a[0]>b[0]:a,b=b,a
 return sum(r*pair(a[1:],k) for k,r in dr(b,a[0]).items())


def mul(a,b):
    out=Counter()
    for h,x in a.items():
        for k,y in b.items():
            z=tuple(i+j for i,j in zip(h,k))
            if z[0]<=1:out[z]+=x*y
    return out


def radial():
    p=[{(0,)*4:4}]
    for j in range(1,9):
        t=Counter()
        for m in range(1,min(4,j)+1):
            v={(0,)*4:j} if m==j else p[j-m]
            for key,val in v.items():
                z=tuple(i+(l==m) for l,i in enumerate(key,1))
                if z[0]<=1:t[z]+=(-1)**(m+1)*val
        p.append(t)
    out=Counter()
    for j in range(9):
        z=Counter()
        for a in parts(j):
            if len(a)>4:continue
            h=(-1)**j*Q(spectral(a),sym(a))
            for b,x in monomial(a).items():z[b]+=x*h
        for b in parts(j):
            u=sum(x*pair(a,b) for a,x in z.items())
            v={(0,)*4:u/Q(sym(b)*2**len(b)*prod(b))}
            for k in b:v=mul(v,p[k])
            for h,r in v.items():out[h+(8-j,)]+=r
    assert all(x.denominator==1 for x in out.values())
    return {h:int(x) for h,x in out.items() if x}


class Gauss:
    def __init__(self,a,b=0):
        self.x,self.y=Q(a),Q(b)

    def __add__(self,t):
        if isinstance(t,Gauss):return Gauss(self.x+t.x,self.y+t.y)
        return Gauss(self.x+t,self.y)

    __radd__=__add__

    def __mul__(self,t):
        if isinstance(t,Gauss):return Gauss(self.x*t.x-self.y*t.y,self.y*t.x+self.x*t.y)
        return Gauss(self.x*t,self.y*t)

    __rmul__=__mul__

    def __sub__(self,t):return self+t*(-1)

    def __pow__(self,n):
        if n==0:return Gauss(1)
        a=self**(n//2)
        return a*a*self if n%2 else a*a

    def conj(self):return Gauss(self.x,-self.y)

    def norm(self):return self.x**2+self.y**2


mom=[Q(1),Q(1,14),Q(1,168),Q(1,1680),Q(1,13440)]


def average(poly,test=0):
    return sum(prod(mom[d] for d in h[1:])*x for h,x in poly.items() if h[0]==test)


def key(n,*indices):return tuple(int(i in indices) for i in range(n+1))


def coefs(V,G):
    n=len(V)
    U=[[Gauss(int(t.real),int(t.imag)) for t in row] for row in V]
    A=[[a*d-b*c for c,d in U] for a,b in U]
    B=[[a*c.conj()+b*d.conj() for c,d in U] for a,b in U]
    # Twice the Lorentz Gram, before and after adjoining the scalar row.
    tab=[2]+[int(B[i][i].x) for i in range(n)]
    H=[tab]+[[tab[i+1]]+[int(x.norm()) for x in y] for i,y in enumerate(A)]
    e=[{}]
    for j in range(1,5):
        cur={}
        for I0 in combinations(range(n+1),j):
            z=det([[H[h][k] for k in I0] for h in I0])
            if z:cur[key(n,*I0)]=Q(z,2**j)
        e.append(cur)
    a,b=[0]*9,[0]*9
    for (*h,k),v in G.items():
        t={key(n):v}
        for l,j in enumerate(h,1):
            for _ in range(j):t=mul(t,e[l])
        a[k]+=average(t)
        b[k]+=average(t,1)*Q(1,4)
    r,s,u=Gauss(0),Gauss(0),Gauss(0)
    pairs=list(combinations(range(n),2))
    d=Q(-1,7)
    for i in range(n):
        area={key(n,j+1,k+1):(A[i][j]*A[i][k]*A[j][k].conj())**2 for j,k in pairs}
        area.update({key(n,0,j+1):(A[i][j]*B[i][j])**2 for j in range(n)})
        z=mul(area,area)
        c=d*16*8*10*7*9
        r+=c*average(z)
        u+=c*average(z,1)*Q(1,4)
    for i,j in pairs:
        v={key(n,k+1):(A[i][k]*A[j][k].conj())**2 for k in range(n)}
        v[key(n,0)]=B[i][j]**2
        v=mul(v,v)
        v=mul(v,v)
        c=2*d*d*8*10*12*14
        a[0]+=c*average(v).x
        b[0]+=c*average(v,1).x/4
        s+=d*d*A[i][j]**8
        for k,l in pairs:
            if len({i,j,k,l})==4:a[0]+=d**4*(A[i][j]**8*A[k][l].conj()**8).x
    return a,b,r,s,u


def read(c,x,y,conjugate=True):
    a,b,r,s,u=c
    t=x*x+y*y
    z=Gauss(x,-y if conjugate else y)
    v=z**4
    f=sum(w*t**k for k,w in enumerate(a))+2*(v*r+v**2*s).x
    h=sum(w*t**k for k,w in enumerate(b))+2*(u*v).x
    return f,h


I4=eye(4)
def direct(points,dx,dy):
    # Calculate F and its second derivative together by Kronecker substitution.
    J=word('IJ')
    out=[]
    for a,b in points:
        def block(y):return add(times(int(y.real),I4),J,int(y.imag))
        c=block(a)+block(b)
        out.append([list(sum(mm(mm(c,t),tr(c)),[])) for t in T])
    H=word('IXI')
    seed=add(times(12*dx,word('JJX')),word('JJZ'),12*dy)
    U=1<<300
    # Sum of absolute values of determinant-square coefficients, uniformly
    # over the corners. The 1-norm includes the formal H term.
    bnd=max(abs(z) for row in seed for z in row)+12+sum(max(abs(v) for row in a for v in row) for a in out)
    from math import factorial
    assert 448**len(points)*(factorial(8)*bnd**8)**2<U//2
    seed=add(seed,H,12*U)
    b=sum(seed,[])
    def ev(v):
        y=[list(v[j:j+8]) for j in range(0,64,8)]
        d=det(y)
        return (d*d)%(U**3)
    z=0
    def run(v,k,wt):
        nonlocal z
        if k==len(points):
            z+=wt*ev(v)
        else:
            for w,x in zip(RANKS,out[k]):
                run([i+j for i,j in zip(x,v)],k+1,wt*w)
    run(b,0,1)
    den=448**len(points)*12**16
    def read(n):return (n+U//2)%U-U//2
    return [Q(read((z+sum(U**l//2 for l in range(1,j+1)))//U**j),den) for j in range(3)]


def aligned(c):
    a,b,r,s,u=c
    F,H=read(c,1,0)
    i=sum(2*k*y for k,y in enumerate(a))
    j=sum(2*k*(2*k-1)*y for k,y in enumerate(a))
    g=(i+8*r.x+16*s.x,8*r.y+16*s.y)
    T=[[j+24*r.x+112*s.x,24*r.y+112*s.y],
       [24*r.y+112*s.y,i-24*r.x-112*s.x]]
    W=(16*H-T[0][0]-T[1][1])/10752
    D=[[(3+(T[j][k]-H)/224/W if j==k else T[j][k]/224/W)-
        g[j]*g[k]/(256*F*W) for k in range(2)] for j in range(2)]
    return dict(F=str(F),H=str(H),w=str(W/F),mean=[str(h/(16*F)) for h in g],
                a=[list(map(str,z)) for z in D])


# Rounding each site entry to four decimal places, in units of 1/10000.
rows={
    3: [[-6837, 10593, 1958, -5009], [-2758, -5938, 1647, 2232], [-3921, -2738, 1891, 806]],
    4: [[-8388, 11674, -2890, -2958], [-1593, -4796, 1433, -228], [-3021, -3503, 1135, -680], [8267, -12578, 3161, 2962]],
    5: [[-8190, 11831, -1930, -2749], [-1780, -4525, 1135, -35], [-3181, -3411, 989, -419], [7897, -12003, 1990, 2711], [-2275, -12669, 2960, 523]],
}


def in_units(c,m):
    # Scale all column entries down by sqrt(m). A site contributes quadratically.
    a,b,r,s,u=c
    return ([Q(v,m**(16-2*j)) for j,v in enumerate(a)],
            [Q(v,m**(14-2*j)) if v else Q(0) for j,v in enumerate(b)],
            r*Q(1,m**12),s*Q(1,m**8),u*Q(1,m**10))


def test(matrix):
    # Positive definite, exact arithmetic.
    (a,b),(c,d)=matrix
    return a>0 and b==c and a*d>b*c


def main():
    g=radial()
    zero=[['0','0'],['0','0']]
    exact={}
    trials={}
    for n in rows:
        rank_one=[(1,0)]*n
        x=aligned(coefs(rank_one,g))
        assert x['F']=='1' and x['H']==str(16+8*n)
        assert x['w']==str(Q(n,84)) and x['a']==zero and x['mean']==['1','0']
        exact[n]=x
        y=aligned(in_units(coefs([(complex(a,b),complex(c,d)) for a,b,c,d in rows[n]],g),10**8))
        assert 1<Q(y['F'])<1+Q(1,10**9) and Q(y['w'])>0
        a=[list(map(Q,z)) for z in y['a']]
        assert test(a) and test([[int(j==k)*Q(1,10**9)-a[j][k] for k in range(2)] for j in range(2)])
        d=[[3*int(j==k)-a[j][k] for k in range(2)] for j in range(2)]
        assert test(d)
        trials[n]=dict(inputs_over_10000=rows[n],F=float(Q(y['F'])),w=float(Q(y['w'])),
                       a=[[float(x) for x in t] for t in a],
                       defect_over_w=[[float(x) for x in t] for t in d])
    # Independent determinant pencil, with all 48^3 corners.
    raw=direct([(1,0)]*3,1,0)
    assert raw==[1,0,20]
    # Perturb two distinct rows off the proportional locus.
    def vary(t):
        a,b,r,s,u=in_units(coefs([(t,0),(0,1),(t,0)],g),t*t)
        return aligned((a,b,r,s,u))
    z=aligned(coefs([(1,0),(0,1)],g))
    assert z['a']==[['3','0'],['0','5/11']]
    assert 0<Q(vary(16)['a'][0][0])<Q(vary(8)['a'][0][0])
    assert exact[3]['a']!=[['3','0'],['0','3']]
    assert Q(z['a'][0][0])!=0 and Q(z['a'][1][1])!=3
    out=dict(rows_one_zero=exact,rounded_trials=trials,direct_slope_test=list(map(str,raw)),
             comparison=z,proof='Both eigenvalues are strictly between 0 and 1/10^9 at every rounded trial.',
             rejected=['a=0 implies a=3I','one variance equal to three suffices'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/52_zeros.json').write_text(json.dumps(out,indent=2)+'\n')
    print('exact',exact[3], 'trials', [z['a'][0][0] for z in trials.values()])


if __name__=='__main__':main()

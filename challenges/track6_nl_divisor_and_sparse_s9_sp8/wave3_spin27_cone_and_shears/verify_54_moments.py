#!/usr/bin/env python3
"""Independent moment factors and the four-coordinate pencil at complex columns."""
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent
# Powers of e1, e2, e3, e4, |z|^2, coefficient. Verifier 53 derives these.
table=[
    (0, 0, 0, 0, 8, 1),
    (0, 0, 0, 1, 4, -6021120),
    (0, 0, 0, 2, 0, 87199580160),
    (0, 0, 1, 0, 5, 86016),
    (0, 0, 1, 1, 1, 7927234560),
    (0, 0, 2, 0, 2, 1610219520),
    (0, 1, 0, 0, 6, -1792),
    (0, 1, 0, 1, 2, -495452160),
    (0, 1, 1, 0, 3, -82575360),
    (0, 1, 2, 0, 0, -9909043200),
    (0, 2, 0, 0, 4, 1290240),
    (0, 2, 0, 1, 0, -158544691200),
    (0, 2, 1, 0, 1, 19818086400),
    (0, 3, 0, 0, 2, -412876800),
    (0, 4, 0, 0, 0, 46242201600),
    (1, 0, 0, 0, 7, 64),
    (1, 0, 0, 1, 3, -96337920),
    (1, 0, 1, 0, 4, 3655680),
    (1, 0, 1, 1, 0, -35672555520),
    (1, 0, 2, 0, 1, 4459069440),
    (1, 1, 0, 0, 5, -107520),
    (1, 1, 0, 1, 1, -5945425920),
    (1, 1, 1, 0, 2, -2229534720),
    (1, 2, 0, 0, 3, 61931520),
    (1, 2, 1, 0, 0, 69363302400),
    (1, 3, 0, 0, 1, -11560550400),
]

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


weights=[7,70,-12,6,-1]
m2=Q(1,168)


def determinant(a):
    return sum((-1)**sum(i>j for i,j in combinations(p,2))*
               prod(row[j] for row,j in zip(a,p))
               for p in permutations(range(len(a))))


def elementary(a,k):
    return sum((determinant([[a[i][j] for j in t]for i in t])
                for t in combinations(range(len(a)),k)),Q(0))


def mm(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)]for row in a]


def trace(a):
    return sum(v[i] for i,v in enumerate(a))


def bar(a):return [[x.conj() for x in r] for r in a]


def number(x):
    assert x.y==0
    return x.x


def evaluate(pairs,point):
    # These five signed quadrature weights are used only to evaluate
    # polynomial identities. The inequalities use the positive density.
    n=len(pairs)
    r=range(n)
    columns=[tuple(Gauss(int(z.real),int(z.imag)) for z in t) for t in pairs]
    a=[[u*y-v*x for x,y in columns] for u,v in columns]
    b=[[u*x.conj()+v*y.conj() for x,y in columns] for u,v in columns]
    pairs=list(combinations(r,2))
    z=Gauss(point[0],-point[1])
    f=h=opposite=area=0
    for w in product(range(5),repeat=n):
        wt=Q(prod(weights[i] for i in w),70**n)
        s=[Q(i,12) for i in w]
        # Diagonal similarity moves both square roots to the right index.
        G=[[z.norm()*s[j]/2 for j,z in enumerate(row)] for row in a]
        M=[[z**2*(s[j]/2) for j,z in enumerate(row)] for row in a]
        N=[[z**2*(s[j]/2) for j,z in enumerate(row)] for row in b]
        K=mm(M,bar(M))
        KM=mm(K,M)
        R=[KM[i][i] for i in r]
        T=[sum(M[i][j]*N[j][i].conj() for j in r) for i in r]
        # Compute D and E by the signed principal minors instead of eigenvectors.
        p=[b[i][i].x/2 for i in r]
        g=[[Q(1)]+[x*y for x,y in zip(p,s)]]+[[x]+row for x,row in zip(p,G)]
        A=-elementary(G,2)
        B=elementary(G,3)
        C=-elementary(G,4)
        D=elementary(g,3)-B
        E=C*-1-elementary(g,4)
        p0=sum(p[i]**2*s[i] for i in r)
        assert -elementary(g,2)-A==p0
        K2=mm(K,K)
        assert number(trace(K))==2*A
        assert number(trace(K2))==2*A**2-8*C
        assert number(trace(mm(K2,K)))==2*A**3-24*A*C+3*B**2
        assert sum(x.norm() for x in R)<=3*B**2-8*A*C
        U=mm(G,G)
        assert all(number(K[i][i])==U[i][i] for i in r)
        pr=dr=0
        for j,k,l,o,norm,t in table:
            q=z.norm()**norm*(-1)**(k+o)*t
            v=q*A**k*B**l*C**o
            if j:dr+=v
            else:
                pr+=v
                if k:dr+=p0*k*q*A**(k-1)*B**l*C**o
                if l:dr+=D*l*q*A**k*B**(l-1)*C**o
                if o:dr+=E*o*q*A**k*B**l*C**(o-1)
        r0=Q(-11520*16)/m2
        radial4=r0*sum(v**2 for v in R)
        radial8=Q(16,49)/m2**2*sum((M[i][j]*M[j][i])**2 for i,j in pairs)
        opposite0=2*Q(13440,49)*256/m2**2*sum(
            ((K[i][j]*K[j][i].conj())**2).x for i,j in pairs)
        opposite1=sum((N[i][j]*K[i][j]*(K[j][i].conj()**2)).x for i,j in pairs)
        assert opposite1>=-sum(p[i]**2*s[i]*U[i][i]**3 for i in r)
        opp=2*Q(13440,49)*128/m2**2*opposite1
        term=r0*(z**4*sum(i*j for i,j in zip(R,T))).x
        f+=wt*(pr+2*(z**4*radial4+z**8*radial8).x+opposite0)
        h+=wt*(dr/4+opp+term)
        opposite+=wt*opp
        area+=wt*term
    f+=sum((a[i][j]**8*a[k][l].conj()**8).x/7**4 for i,j in pairs for k,l in pairs
           if len({i,j,k,l})==4)
    return [f,h,opposite,area]


def main():
    for j in range(5):
        assert sum(h*Q(i,12)**j for i,h in enumerate(weights))/70==Q(1,prod(16-2*i for i in range(1,j+1)))
    sites=[(1,1),(0,1),(1+2j,1)]
    u=evaluate(sites,(1,2))
    v=evaluate([(1,0),(0,1),(1,1),(1,1j)],(1,0))
    assert u[:2]==[Q(653178733,49),Q(5989917112,49)]
    assert v[:2]==[Q(20430544,2401),Q(36425472,343)]
    # Reversing the phase, losing the single-volume derivative, or
    # taking only half of the paired-volume derivative changes the answer.
    w=evaluate(sites,(1,-2))
    assert all(i!=j for i,j in zip(u[:2],w[:2]))
    assert u[1]-u[3]!=Q(5989917112,49)
    assert v[1]-v[2]/2!=Q(36425472,343)
    out=dict(three=list(map(str,u)),four=list(map(str,v)),quadrature=[5**3,5**4],
             fields=['mass','common second derivative','opposite volumes in derivative',
                     'one volume in derivative'],
             rejected=['conjugate point','lose mixed area term','halve opposite volumes'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/54_moments.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out)


if __name__=='__main__':main()

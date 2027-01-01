#!/usr/bin/env python3
"""Regular components: projector spans, minor evaluations and rank-distance counts."""
import json
from itertools import combinations as sets, product, permutations
from pathlib import Path

HERE=Path(__file__).resolve().parent
J=range(4)
E=tuple(tuple(int(i==j) for j in J) for i in J)
ZERO=(0,)*4


def add(x,y,s=1):
    return tuple(a+s*b for a,b in zip(x,y))


def scale(t,x):
    return tuple(t*u for u in x)


def tr(a):
    return tuple(zip(*a))


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def mm(x,y):
    return tuple(tuple(dot(a,b) for b in tr(y)) for a in x)


def outer(x,y):
    return tuple(scale(a,y) for a in x)


def flat(m):
    return sum(tuple(m),())


def rank(A,p=1009):
    B={}
    for row in A:
        x=[a%p for a in row]
        while any(x):
            j=next(i for i,t in enumerate(x) if t)
            if j in B:x=[(a-x[j]*b)%p for a,b in zip(x,B[j])]
            else:
                c=pow(x[j],-1,p)
                B[j]=[c*a%p for a in x]
                break
    return len(B)


def conj(x):return x[0],-x[1],-x[2],-x[3]


def q(x,y):
    a,b,c,d=x;h,i,j,k=y
    return a*h-b*i-c*j-d*k,a*i+b*h+c*k-d*j,a*j+c*h+d*i-b*k,a*k+d*h+b*j-c*i


def left(x):
    return tr(tuple(q(x,e) for e in E))


def ant(x,y):return add(q(x,y),q(y,x))


def five():
    # Normalized all-active test with pairwise imaginary inner products r-r^2.
    # r=2, u_i dot u_j = -2. Four independent evaluation vectors.
    u=[(2,1,0,0),(2,-2,1,0),(2,-2,-6,1)]
    w=(4,0,0,0)
    assert rank([E[0]]+u)==4
    for x,y in sets(u,2):
        assert q(add(add(x,y),E[0],-1),w)==ant(x,y)
    assert all(add(w,x,-1)==conj(x) for x in u)
    # Identity on each difference, including a nonzero imaginary axis.
    differences=0
    for v in product(range(-1,2),repeat=3):
        d=(0,)+v
        if not any(d):continue
        for x in u+list(E):
            val=q(conj(d),ant(x,d))
            assert val[0]==2*x[0]*dot(d,d)
            assert rank([d[1:],val[1:]])==1
            differences+=1
    # Degenerate last direction. At least two independent imaginary vectors
    # make the two remaining anticommutator equations certify zero real part.
    assert all(ant(x,y)==ZERO for x,y in sets(E[1:],2))
    assert any(ant(add(E[1],E[0]),y)!=ZERO for y in E[2:])
    # Local row and column support with six independent squares.
    d=tuple(scale(1 if j<3 else 3,x) for j,x in enumerate(E))
    C=[left(x) for x in E]
    assert rank(list(map(flat,C))+[flat(d)])==5
    rays=[add(x,E[3],s) for x in E[:3] for s in (-1,1)]
    proj=[flat(outer(x,x)) for x in rays]
    goals=[add(flat(mm(c,tr(d))),flat(mm(d,tr(c)))) for c in C]
    assert rank(proj)==rank(proj+goals)==6
    assert all(rank(proj[:i]+proj[i+1:]+goals)==6 for i in range(6))
    assert all(rank(proj[:i]+proj[i+1:])==5 for i in range(6))
    # Perturbing one diagonal entry destroys the span.
    f=list(d);f[0]=scale(2,E[0])
    assert rank(proj+[flat(f)])==7
    return dict(normalized_pairs=3,difference_tests=differences,nonclifford_local_minimum=6,
                failed_deletions=6,diagonal_fault_detected=True)


def minors():
    triples=[(a,b) for n in range(5) for a in sets(J,n) for b in sets(J,n)]
    def test(a,b):
        L=[[0]*4 for _ in J]
        for i,j in zip(a,b):L[i][j]=1
        return tuple(tuple(x) for x in L)
    def det(t,r,c):
        if not r:return 1
        return sum((-1)**i*t[r[0]][j]*det(t,r[1:],c[:i]+c[i+1:]) for i,j in enumerate(c) if t[r[0]][j])
    def ev(m):return tuple(det(m,a,b) for a,b in triples)
    m0=((1,-1,2,0),(0,2,1,1),(1,-1,0,-2),(2,-1,1,3))
    u=(1,2,-2,3);x=(3,-2,1,1)
    def along(v,t=1):
        return tuple(add(a,b,t) for a,b in zip(m0,outer(u,v)))
    values=[ev(test(a,b)) for a,b in triples]
    assert rank(values)==len(triples)==70 and rank(values[:-1])==69
    f=ev(m0);delta=add(ev(along(x)),f,-1)
    assert ev(along(x,3))==add(f,delta,3)
    s=f
    for i in J:s=add(s,add(ev(along(E[i])),f,-1),x[i])
    assert s==add(f,delta)
    bad=tuple(add(a,b) for a,b in zip(m0,E))
    bad2=tuple(add(a,b,2) for a,b in zip(m0,E))
    assert ev(bad2)!=add(ev(bad),add(ev(bad),f,-1))
    return dict(by_degree=[sum(len(u)==k for u,v in triples) for k in range(5)],
                independent=rank(values),deleted_corner=rank(values[:-1]),wrong_direction_detected=True)


def packing():
    # A third coplanar triple on six lines spanning four-space would
    # require a new third line outside the span of all the preceding ones.
    H=list(map(set,sets(range(6),3)))
    def possible(lst):
        if any(len(u&v)>1 for u,v in sets(lst,2)):return False
        for order in permutations(lst):
            dim=0;seen=set()
            for v in order:
                dim+=max(0,2-len(seen&v));seen|=v
            if dim+6-len(seen)<4:return False
        return True
    pairs=sum(possible(c) for c in sets(H,2))
    triples=sum(possible(c) for c in sets(H,3))
    assert pairs>0 and triples==0
    # Actual two-triple example, with independent symmetric squares.
    U=[E[0],E[1],add(E[0],E[1]),E[2],E[3],add(E[2],E[3])]
    assert rank(U)==4 and rank([flat(outer(x,x)) for x in U])==6
    assert sum(rank([U[i] for i in h])==2 for h in H)==2
    # At most two chosen rays in addition to a prescribed ray in one plane.
    # A four-ray planar fault has a dependent square.
    assert rank([flat(outer(x,x)) for x in U[:3]+[add(E[0],E[1],2)]])==3
    # Double-count the selected paths by endpoint. Endpoints whose image
    # contains a triple use at most six paths, and at most 144 in all.
    n1=6*4;paths=n1*5*3;cap=2*3*4*2*3
    n2=min((t+5)//6+(paths-t+3)//4 for t in range(cap+1))
    # Independently minimize the number with integer capacities.
    def fit(n):return max(min(cap,6*i)+4*(n-i) for i in range(n+1))
    assert fit(n2-1)<paths<=fit(n2)
    # Projection criterion for a simultaneous rank-two endpoint.
    num=0
    for a,b,c,d in product(range(-1,2),repeat=4):
        s=((a,b,1,0),(c,d,0,1),ZERO,ZERO)
        t=tuple(add(u,v,-1) for u,v in zip(E,s))
        assert (rank(t)==2)==((a,b,c,d)==(1,0,0,1))
        num+=1
    # At least three positions per direction unless the base has rank one
    # and one special direction. Nine endpoints would force even counts
    # in every direction, but 3*3 is odd.
    cases=[]
    for a in product([3,4],repeat=6):
        total=3*sum(a)
        lower=(total+5)//6
        if lower*6==total and any(3*k%2 for k in a):lower+=1
        cases.append(lower)
    exceptional=(5*4*3+5)//6
    extra=min([exceptional]+cases)
    assert min(cases)==10 and exceptional==10
    # The hyperplane identity for two obstructions would make L_h(z)=z b
    # on a 3-space. A nonreal quaternion has a 2-space centralizer.
    centralizers=0
    for x in product(range(-1,2),repeat=4):
        if x[1:]==ZERO[1:]:continue
        assert rank([add(q(x,y),q(y,x),-1) for y in E])==2
        centralizers+=1
    # Sharpness for this hyperplane test alone in dimension two.
    h=E[1]
    assert all(q(h,y)==q(y,h) for y in E[:2]) and q(h,E[2])!=q(E[2],h)
    # One saturated endpoint has even counts in each contributing direction.
    assert all(3*3!=2*z for z in range(10))
    lower=2*(1+n1)+n2+extra
    assert lower==138 and 6*(extra-1)==6*3*3
    return dict(possible_pairs=pairs,possible_triples=triples,rank_one_neighbors=n1,
                rank_two_paths=paths,triple_path_cap=cap,rank_two_neighbors=n2,
                one_less_capacity=fit(n2-1),projection_tests=num,extra=extra,
                parity_cases=len(cases),centralizer_tests=centralizers,
                regular_slope_lower_bound=lower)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    out=dict(projectors=five(),minors=minors(),packing=packing())
    path=HERE/'receipts/120_squares.json'
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(out,indent=2)+'\n')
    print('120 passed',out)

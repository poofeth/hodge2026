#!/usr/bin/env python3
"""Exact slope certificates for the two-scale monad, at ranks through 17."""
import json
from copy import deepcopy
from pathlib import Path
from bisect import bisect_right
from fractions import Fraction as F
from itertools import combinations
from math import lcm
D=(5,-10,10,-5,1)
def psi(W):
    thresholds=[]
    counts=[0]
    sums=[0]
    for t,w in sorted(W):
        assert w>0
        thresholds.append(t)
        counts.append(counts[-1]+w)
        sums.append(sums[-1]+w*t)
    def function(z,r):
        answer=0
        for j,d in enumerate(D):
            u=z+j*r
            k=bisect_right(thresholds,u)
            answer+=d*(counts[k]*u-sums[k])
        return answer
    return function

def near(row):
    s,U,L,N,B,w=row
    assert min(map(min,w))>=0 and B>=0 and (L or B==0) and s in (-1,1)
    # Units of 1/N. r=1+s*lambda/N, t=i-j*lambda/N.
    cap=U*N//2
    assert 2*cap==U*N
    weights=[(N*i,N*i-j,x) for i,v in enumerate(w,1) for j,x in enumerate(v) if x]
    assert all(a>=N and b>=max(N,N+s) for a,b,_ in weights)
    m=sum(v*d for a,b,v in weights for j,d in enumerate(D) if a<=N*j)
    xy=[]
    for step in (0,s):
        lines={(0,0),(cap,cap-4*step)}
        if not step:lines.add((N*L,N*L))
        for a,b,v in weights:
            for j in range(5):
                lines.add((a-j*N,b-j*(N+step)))
        # An interior crossing would add a missing vertex.
        assert all((a-c)*(b-d)>=0 for (a,b),(c,d) in combinations(lines,2))
        xy.append(lines)
    margins=[]
    for f in (0,1):
        r=N+s*f
        P=psi([(a if not f else b,x) for a,b,x in weights])
        lo=min(P(x,r)-m*(x-r) for x in set(p[f] for p in xy[1]) if 0<=x<=cap-4*s*f)
        hi=max(P(y,N)-m*(y-N)+f*B*(y>=N*L)
               for y in set(p[f] for p in xy[0]) if 0<=y<=cap)
        gap=17*(lo-hi)+f*B
        assert gap>=0 and (f==0 or gap>0), (row[:4],f,gap,m)
        margins.append(gap)
    a,b=sorted([F(1),F(N+s,N)])
    return (a,b,F(L),F(U,2)),dict(nonzero=len(weights),scaled_margins=margins,
             no_crossing=[len(t) for t in xy],slope=m)

def away(row):
    low,high,U,L,N,m,n,B,w=row
    assert min(w)>=0 and B>=0 and (L or B==0)
    low,high=F(low),F(high)
    g=lcm(24,low.denominator,high.denominator)
    B*=g
    # Units of 1/(Ng). Allow all intersections of the five slopes.
    c=N*g
    cap=U*c//2
    lo=int(low*c)
    hi=int(high*c)
    weights=[(i*g,v) for i,v in enumerate(w,1) if v]
    assert all(t>=max(hi,c) for t,v in weights)
    P=psi(weights)
    sy={0,cap,L*c}|{t-j*c for t,v in weights for j in range(5)}
    worst=max(P(y,c)-n*(y-c)+B*(y>=L*c) for y in sy if 0<=y<=cap)
    # Lines x+j*r=t.
    lines={(0,0),(4,cap+4*c)}|{(j,t) for t,v in weights for j in range(5)}
    points={(r,t-j*r) for j,t in lines for r in (lo,hi)}
    for (j,t),(k,h) in combinations(sorted(lines),2):
        if k==j:continue
        assert (h-t)%(k-j)==0
        r=(h-t)//(k-j)
        if lo<=r<=hi:points.add((r,t-j*r))
    points=[(r,x) for r,x in points if 0<=x<=cap+4*(c-r)]
    best=min(P(x,r)-m*(x-r) for r,x in points)
    gap=17*(best-worst)+B
    assert gap>0,(row[:5],gap)
    return (low,high,F(L),F(U,2)),dict(nonzero=len(weights),scaled_margin=gap,vertices=len(points))

def cover(rect):
    # Rectangles closed. Adjacent sides cover their junction.
    for a,b,c in ((F(0),F(1),F(19,2)),(F(1),F(11,5),F(7))):
        cuts=sorted({a,b}|{p for r in rect for p in r[:2] if a<p<b})
        for i,j in zip(cuts,cuts[1:]):
            top=0
            for L,U in sorted((L,U) for lo,hi,L,U in rect if lo<=i and hi>=j):
                assert L<=top or top>=c
                top=max(top,U)
            assert top>=c,(i,j,top,c)

# Small integer certificates. Each near row gives sign, twice the top cut U,
# lower cut L, denominator N, bonus at the far end and weights w[i,j].
# The threshold is i-j*abs(a/c-1), with i starting at 1 and j at 0.
# Other rows give two ratio endpoints, 2U, L, N, two slopes, bonus, weights.
# Their thresholds are i/N starting with i=1. Bonuses in both tables
# are expressed in the same units as the thresholds multiplied by N.
NEAR=[
  (1, 14, 0, 6, 0, [[0, 0, 0], [0, 0, 800], [0, 0, 0], [2323, 10031, 5246], [0, 73385, 22615], [18000, 225385, 56615], [130692, 528693, 56615], [509385, 914307, 28308], [1344000, 1276000, 0], [2843077, 1396923, 0]]),
  (-1, 10, 0, 8, 0, [[0, 0, 0, 0, 0], [54344, 31436, 8491, 0, 0], [47336, 144974, 59891, 12737, 0], [17535, 201610, 198961, 65401, 8491], [0, 184876, 340279, 185709, 42456], [26288, 194536, 280893, 384947, 137981], [70112, 261013, 0, 503930, 350260], [0, 0, 0, 0, 753335]]),
  (-1, 12, 5, 8, 48807632, [[0, 0, 0, 0, 0], [407213, 179162, 0, 0, 0], [829039, 916193, 490895, 0, 0], [1031317, 2082562, 1770061, 557181, 0], [1052320, 3051944, 3817916, 2474172, 311733], [1276021, 2716874, 6207940, 6561655, 1796120], [2184931, 0, 7256348, 13475058, 6026438], [0, 0, 0, 22704179, 16298841], [0, 0, 0, 0, 37633025]]),
  (-1, 14, 6, 10, 9616601, [[0, 0, 0, 0, 0, 0, 0], [3955, 0, 0, 0, 0, 0, 319], [46072, 25643, 14936, 10201, 0, 0, 0], [101704, 111690, 67798, 54119, 25101, 0, 0], [146386, 242984, 189631, 149360, 121237, 25406, 1276], [191015, 349899, 388908, 307618, 297937, 182475, 6578], [283513, 302663, 651581, 534676, 528326, 592532, 85919], [405641, 0, 869105, 766198, 857134, 1332228, 382184], [0, 0, 398991, 813609, 1375605, 2433905, 1111140], [0, 0, 0, 0, 0, 3151151, 2560149]]),
  (-1, 16, 7, 10, 9765925, [[17519, 0, 0, 0, 0, 0, 0], [0, 1953, 74, 0, 0, 0, 0], [5874, 0, 0, 0, 0, 0, 0], [51583, 25122, 12585, 8434, 0, 0, 0], [112854, 115347, 61401, 48313, 23904, 736, 0], [162809, 260125, 180783, 135987, 115710, 27254, 1472], [212289, 389510, 384299, 281149, 282298, 187698, 5777], [303981, 374057, 664838, 486837, 493437, 601526, 85954], [460840, 0, 981581, 653687, 856389, 1312361, 386717], [0, 0, 626257, 473150, 1708962, 2228247, 1124459], [0, 0, 0, 0, 0, 3095045, 2585780]]),
  (-1, 19, 8, 20, 13103396, [[24865, 0, 0, 0, 0, 0, 0], [21986, 209, 0, 0, 0, 0, 2670], [0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0, 0], [29613, 40130, 22867, 24565, 7150, 0, 0], [87293, 118846, 108733, 99029, 66417, 16982, 0], [144450, 233879, 269935, 249494, 224832, 107253, 13407], [174040, 374170, 470508, 502830, 504163, 371907, 88882], [150564, 519916, 626072, 886677, 855133, 999395, 313618], [97497, 525370, 581073, 1239243, 1481334, 2100023, 813335], [0, 0, 0, 775169, 3443142, 3276738, 1829326], [0, 0, 0, 0, 2101748, 3517659, 3704968], [0, 0, 0, 0, 0, 0, 0]]),
]
AWAY=[
  ('7/6', '11/5', 14, 0, 3, 264969, 410667, 0, [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 139640, 125330, 0, 421350, 517921, 385575, 1053376, 951781, 1648511, 2389256, 1984627, 2724383, 6865315, 4153079, 2962113, 16796655, 7847333, 2123971, 33955803, 12793235, 0, 0]),
  ('0', '7/8', 10, 0, 5, -1358811, -1776070, 0, [0, 0, 0, 0, 0, 41637, 230189, 292219, 522154, 846834, 900044, 1175031, 1557886, 2272214, 2265494, 2876607, 3069363, 3767627, 4256841, 5337969, 5798968, 5315664, 5860382, 6173963, 11016703, 9021020, 6484063, 5743394, 8412770, 20124598, 11381273, 4082143, 0, 11531562, 32508180, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]),
  ('0', '7/8', 12, 5, 5, 96069, 878692, 40294729, [0, 0, 0, 0, 0, 185556, 71723, 151111, 69528, 244815, 179748, 200760, 202826, 364424, 174936, 67886, 484006, 177603, 178668, 124906, 397508, 691692, 0, 0, 76535, 1534514, 943433, 76189, 727677, 0, 3307062, 1636504, 1142842, 2058236, 2698454, 3281106, 3245080, 4064305, 2121065, 3531089, 1482601, 8391106, 0, 0, 0, 0, 0, 0, 0, 0]),
  ('0', '9/10', 14, 6, 4, 163454, 1788329, 84568644, [0, 0, 0, 0, 293053, 311356, 278847, 344597, 607033, 485416, 897973, 293626, 854023, 1217634, 185856, 1299896, 1130309, 1716576, 0, 2568695, 2925545, 2714107, 3317096, 1057790, 8829697, 6154032, 9520592, 0, 17492428, 14706682, 11957653, 11699691, 21224011, 20961756, 16932354, 16513024, 16292863, 28399177, 0, 0, 0, 0, 0, 0]),
  ('0', '9/10', 16, 7, 3, -184276, 1580102, 71426153, [0, 0, 0, 279727, 360026, 161327, 581742, 967825, 0, 1195619, 620777, 1155495, 1150032, 641706, 3932852, 1512744, 3228893, 7302670, 5110876, 10851448, 9228974, 15704570, 21757869, 13716456, 33267751, 29355266, 29654978, 47796048, 31651740, 33950111, 57936573, 0, 0, 0, 0, 0]),
  ('0', '9/10', 19, 8, 3, -49434, 3658177, 140517457, [0, 0, 0, 692227, 644209, 315315, 983464, 1339406, 0, 1107580, 0, 1364599, 0, 0, 3865533, 0, 4926748, 9895333, 3263359, 17936714, 19615138, 17794370, 36498324, 37152556, 45019172, 66143371, 62361360, 79785750, 120467014, 86955957, 110363936, 216201026, 67061415, 106175544, 285436555, 0, 0, 0, 0, 0]),
  ('9/10', '19/20', 19, 8, 4, 185123, 326882, 10114571, [0, 0, 0, 0, 51660, 51953, 61050, 13278, 81490, 77563, 64471, 0, 86296, 51220, 6843, 8978, 133174, 0, 0, 174729, 283943, 163630, 189581, 618259, 715459, 845182, 769632, 1382724, 1638124, 2169499, 2160253, 2441234, 3123686, 4031970, 5000753, 3687880, 4806385, 6429887, 9956541, 4817860, 5571579, 9298811, 17529548, 3223638, 4654075, 9769817, 21470182, 0, 0, 0, 0, 0, 0, 0]),
]

def peak():
    # The continuous proof uses these exact extrema and signs. Check
    # the two single-atom splines on *every* interval of linearity.
    K=lambda u:sum(v*max(u-j,0) for j,v in enumerate(D[::-1]))
    assert [K(i) for i in range(6)]==[0,1,-3,3,-1,0]
    assert all(K(i+1)-K(i)==s for i,s in enumerate([1,-4,6,-4,1]))
    assert [K(F(i,4)) for i in (5,10,15)]==[0,0,0]
    assert 2*(F(19,2)-2+F(5,4))>17
    assert 17-7<=2*(7-2) and 17-7-6==7-3
    # g3-2g2 >= 3(g2-5g1-5d) + 5g1 + 5(e-d) + 10(2d-f)
    # with e>=d, 0<=f<=2d. Coordinates are g2,g1,d,e,f.
    rhs=[[3,-15,-15,0,0],[0,5,0,0,0],[0,0,-5,5,0],[0,0,20,0,-10]]
    assert [sum(v) for v in zip(*rhs)]==[3,-10,0,5,-10]
    # For convex X, check the two increment comparisons on hinges.
    tests=0
    for a in range(11,23):
        for z in range(31):
            X=lambda i:max(i-z,0)
            d=X(10)-X(20-a)
            e=X(20)-X(30-a)
            f=X(10)-X(30-2*a)
            assert e>=d>=0 and 0<=f<=2*d
            tests+=1
    return dict(rank_limit=17,unit_knots=[K(i) for i in range(6)],increment_tests=tests)

def counterexample():
    X={0:944,1:92,2:448,5:124}
    Y={0:945,2:448,3:140,22:20,24:20,26:15,28:10,30:6,32:3,34:1}
    for v,a in ((X,1),(Y,2)):
        assert sum(v.values())==1608
        assert sum(i*n for i,n in v.items())==a*1608
    def call(v,a,t):
        return sum(n*d*max(i+j*a-t,0) for j,d in enumerate(D) for i,n in v.items())
    test=[call(Y,2,t)-call(X,1,t) for t in range(-1,44)]
    assert min(test)==0 and max(test)==8990
    assert test[0]==test[1]==test[-1]==0
    # Check the prefix-sum evaluator independently on all these thresholds.
    for t in range(44):
        P=psi([(t,1)])
        assert test[t+1]==sum(n*P(i,2) for i,n in Y.items())-sum(n*P(i,1) for i,n in X.items())
    return dict(rank=1608,x=X,y=Y,knots_from_minus_one=test)

def reject(fun,arg):
    try:fun(arg)
    except AssertionError:return 1
    raise AssertionError('accepted a planted fault')

def main():
    rows=[near(r) for r in NEAR]+[away(r) for r in AWAY]
    cover([r[0] for r in rows])
    missing=0
    for i in range(len(rows)):
        missing+=reject(cover,[z[0] for j,z in enumerate(rows) if i!=j])
    faults=0
    for row in NEAR:
        bad=deepcopy(row)
        # Positive perturbation of a weight, breaking equality at ratio one.
        bad[-1][3][0]+=10000
        faults+=reject(near,bad)
    for row in AWAY:
        bad=deepcopy(row)
        # Keep thresholds but break the affine minorant by a positive atom.
        bad[-1][int(3*row[4])]+=10**12
        faults+=reject(away,bad)
    out=dict(peak=peak(),larger_input=counterexample(),missing_cases_rejected=missing,
             faulty_weights_rejected=faults,certificates=[dict(rectangle=list(map(str,b)),**d) for b,d in rows],
             checked_vertices=sum(d.get('vertices',0) for b,d in rows))
    root=Path(__file__).resolve().parent/'receipts'
    root.mkdir(exist_ok=True)
    (root/'167_scale_bound.json').write_text(json.dumps(out,indent=2)+'\n')
    print('167 passed',len(rows),'rectangles',out['checked_vertices'],'fixed threshold vertices')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    main()

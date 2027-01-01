#!/usr/bin/env python3
"""An exact rational SOS certificate at the upper vertex of the metric triangle.

Each block is (subset sizes, integer row matrix, common denominator,
lower triangle of a strictly positive Gram matrix). No solver or third-party
library is used. The 12 remaining scalars multiply the orthonormality equations.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import comb, lcm, prod
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
CERT = {"blocks": [
    [[0, 0, 0], [[0, 0, -1, 0, 0, 0, 0, 0, 0, 1, 0, 0], [0, 0, 1, 0, -2, 0, 0, 0, 1, 0, 0, 0], [-2, 0, 1, 0, 0, -1, 2, 0, 0, 0, 0, 0], [2, 0, 1, 0, -1, -2, 3, 0, 0, 0, 0, 0], [-1, 0, 1, 0, 1, 1, 1, -2, 0, 1, -3, 1], [0, 0, -1, -5, 0, -3, 0, 1, 0, -1, 0, 0]], 46495433367576136018633549603754956800, [1112984436236353755946040593639884278400, -21794734391051313758734476376760136000, 124229986028992488424786515347532775200, 1978235391561090912167799305797261677600, 934267614229732983124417887350451163200, 14320593477213449893739133277956526694400, -1219778634752505193363839527886008944800, -472753908171530757267204965044968356038, -8049019049643057570691201958333295402584, 4582706151291722906336569232820097929600, 226665237666933663090838554318305414400, 30483834559834638598501085477503612586, 697431500513642040279503244056324352000, -397846753930201546707684664720100139608, 65046421055971087019673991253227340104, 296408387718297867118788878723937849600, -102342104514052090123229448246457411409, -122777003736255734174204216922415432800, -12052690280443678844479601183993543331, 30121896819506923519042750793768572757, 176937269417004303611621410697644473216]],
    [[0, 0, 1], [[1, -5, 0, 0, 1, 0], [2, 0, -3, 5, -2, 1], [-7, 0, -1, 5, 0, 0]], 619939111567681813581780661383399424000, [280909909929105821779244362189352864000, 47931615016915876357020664887290192851, 177167068033950214638874008157700361658, -329378005010148220083837402681630342219, -100758832095538292321729350143263657909, 920222118733277692035455669240983520000]],
    [[0, 1, 0], [[0, 1, -1, 1, 0, 0, 0, 0], [0, -1, 0, 1, 1, 0, 0, 0], [0, 1, 1, 0, 0, 1, 0, 0], [0, 0, 0, 0, -1, 1, -1, 1]], 2324771668378806800931677480187747840, [192956048475440964477329230855583070720, -41119398884450145291479045430820789920, 14057603682228097374383737263010287720, 41010425212494888722685373048936989240, -13832302080281430935522314754248213113, 16019129777422715612669840136918699960, -56121441056957132928741276670157350200, 12604621389491343123801438837892945320, -11405910997983520867071042637171137840, 53900038364535199714041487007046934859]],
    [[0, 1, 1], [[1, 1, 0, 0], [1, -2, 1, 0]], 7749238894596022669772258267292492800, [1867549553538459794048273365985278041509, -269252559871029529582316992389677043213, 64875130996525522894165207817095833693]],
    [[0, 2, 0], [[-1, 1, 0, 0], [-1, -2, 1, 0]], 1937309723649005667443064566823123200, [282120728506386450321396277543617316000, 34839339383074607903685794614077543765, 25476098830212697172987103009492851951]],
    [[1, 0, 0], [[0, -1, -3, -1, 0, 0, 3, 0, 0], [-9, 0, 3, 0, 3, 0, 3, 0, 0], [0, -4, 3, 8, 0, 3, 6, 0, 0], [3, -19, 12, -13, -3, -12, 3, -9, 3]], 1245413393774360786213398650100579200, [4514623552432057850023570106614599600, -661625865442629167675868032865932700, 214055427054968260130427892986037050, 369732101276763358407102724248609450, 38919168555448774569168707815643100, 214055427054968260130427892986037050, -116757505666346323707506123446929300, 75006006079788030534824643962716609, 75982750491073434541653938488375245, 59678529440106205902907651600441998]],
    [[1, 0, 1], [[0, 1, 1, 0, 0], [-5, -3, 3, 1, 1]], 2214068255598863619934930933512140800, [284922908642378762090376424506343619200, 207568898962393464368899775016763200, 1230415863176372136890986921770831309]],
    [[1, 1, 0], [[-3, -2, 0, 1, 0, 0], [-2, 7, -3, 2, -1, 1]], 2656881906718636343921917120214568960, [17643356411803444471356480876424872000, 16177953546929997741790992435976833815, 15510156656311679954002522163830456358]],
    [[1, 2, 0], [[1, 1, 0]], 11070341277994318099674654667560704, [72786314605894492157169342603339877]],
    [[2, 0, 0], [[1, 0, -1, 1, 0, 0], [2, -3, 4, 2, -3, 1]], 64, [1611, -170, 36]],
    [[2, 0, 1], [[-3, -3, 1]], 32, [19]],
    [[2, 1, 0], [[-1, 1, -1, 1]], 1239878223135363627163561322766798848, [841153069150335882191838318189318929]],
    [[3, 0, 0], [[-3, -3, 1]], 774923889459602266977225826729249280, [834013044392669296132105710063781223]],
    [[3, 0, 1], [[1]], 484327430912251416860766141705780800, [2436822436334860401031242629727744411]]],
    "ideal": [
    '-10417958305300955581825709657648691664683/2214068255598863619934930933512140800',
    '5375673313038920061928172600439972622467/7749238894596022669772258267292492800',
    '1805395961344383665735468302928681540969/23247716683788068009316774801877478400',
    '-169618070037706986511737994720535926459/1328440953359318171960958560107284480',
    '2414317907940418678158330942709924954397/23247716683788068009316774801877478400',
    '-80355921178129452758200541305389644899/5811929170947017002329193700469369600',
    '-55740537881312719791173960270069659103/1937309723649005667443064566823123200',
    '-1513485187980329104550772834595768212653/46495433367576136018633549603754956800',
    '-1514478100271499226037994306082383416119/46495433367576136018633549603754956800',
    '20414146272767162855717972703970466039/484327430912251416860766141705780800',
    '-2832394532530397760259186239687820438497/15498477789192045339544516534584985600',
    '-693983311370530304161616594659335704209/15498477789192045339544516534584985600']}

GROUPS = [('JII','XJI','XXJ','XZJ','ZIJ','ZJX','ZJZ'),
          ('XII','JIJ','JJX','JJZ','ZII'), ('IXJ','IJI','IZJ')]
N = (7,5,3)
O = (0,0,0)
H = (0,1,0)
TYPES = list(product(range(4),range(3),range(2)))


def sym(s):
    return (int(s[0] in (1,2))+int(s[1] == 2)+s[2]) % 2 == 0


SYM = [k for k in TYPES if sym(k)]


def sub(x,y):
    return all(a<=b for a,b in zip(x,y))


def labels(s):
    return product(*(combinations(range(n),d) for n,d in zip(N,s)))


def pauli(word):
    """Six-bit shift and sign masks in a single integer. Ignore a common sign."""
    shift = sign = 0
    for c in word:
        shift = shift*2+int(c in 'XJ')
        sign = sign*2+int(c in 'JZ')
    return shift*64+sign


def chi(a,b):
    return (-1)**((((a>>6)&b)^((b>>6)&a)).bit_count())


def code(sets):
    z = 0
    for i,tup in enumerate(sets):
        for k in tup:
            w = GROUPS[i][k]
            z ^= pauli(w+'III' if not i else 'III'+w)
    return z


def masks(sets):
    return tuple(sum(1<<i for i in w) for w in sets)


def universe():
    letters = []
    for i,group in enumerate(GROUPS):
        axes = [pauli(x+'III' if not i else 'III'+x) for x in group]
        assert all(chi(a,b) == -1 for a,b in combinations(axes,2))
        assert all(chi(a,b) == 1 for a,b in product(letters,axes))
        letters.extend(axes)
        t = 0
        for a in axes:
            t ^= a
        assert t == 0
    z = {}
    for s in TYPES:
        for S in labels(s):
            a = code(S)
            assert a not in z
            assert sym(s) == ((((a>>6)&a).bit_count()%2)==0)
            z[a] = (s,masks(S))
    assert len(z) == 4096
    return {a:v for a,v in z.items() if sym(v[0])}


def keys():
    # Orbits of ordered commuting pairs, identifying the two orders.
    for i,x in enumerate(SYM):
        for y in SYM[i:]:
            for t in product(*(range(min(a,b)+1) for a,b in zip(x,y))):
                if (sum(a*b for a,b in zip(x,y))+sum(t)) % 2 == 0:
                    yield x,y,t


KEYS = list(keys())


def rep(x,y,t):
    a = tuple(tuple(range(i)) for i in x)
    b = tuple(tuple(range(k))+tuple(range(i,i+j-k)) for i,j,k in zip(x,y,t))
    return code(a),code(b)


def pairing(a,b,z):
    u,x = z[a]
    v,y = z[b]
    return (min(u,v),max(u,v),tuple((j&k).bit_count() for j,k in zip(x,y)))


def det(m):
    x = [r[:] for r in m]
    if len(x)==1:
        return x[0][0]
    last = 1
    for k in range(len(x)-1):
        piv = x[k][k]
        if not piv:
            return 0
        for i in range(k+1,len(x)):
            for j in range(k+1,len(x)):
                q,r = divmod(piv*x[i][j]-x[i][k]*x[k][j],last)
                assert r==0
                x[i][j] = q
        last = piv
    return x[-1][-1]


@lru_cache(maxsize=None)
def entry(n,d,x,y,t):
    """Inner product of projected d-subset incidence columns of two sets."""
    return sum(Q((-1)**(d-i)*comb(t,i)*comb(x-i,d-i)*comb(y-i,d-i),
                 comb(n-d-i+1,d-i)) for i in range(d+1))


def projections():
    ranks = []
    for n in N:
        row = []
        for d in range(n//2+1):
            S = [set(c) for c in combinations(range(n),d)]
            m = [[entry(n,d,d,d,len(a&b)) for b in S] for a in S]
            assert all(sum(x*y for x,y in zip(a,b)) == m[i][j]
                       for i,a in enumerate(m) for j,b in enumerate(m))
            r = sum(m[i][i] for i in range(len(m)))
            assert r == comb(n,d)-(comb(n,d-1) if d else 0)
            row.append(int(r))
            for x in range(d,n//2+1):
                for y in range(d,n//2+1):
                    for t in range(min(x,y)+1):
                        u,v = set(range(x)),set(range(t))|set(range(x,x+y-t))
                        assert sum(m[i][j] for i,a in enumerate(S) for j,b in enumerate(S)
                                   if a<=u and b<=v)==entry(n,d,x,y,t)
        ranks.append(row)
    return ranks


def target():
    # 2688 q_B is a weighted sum of <Y,A X>^2. Expand X X^t in the
    # orthogonal basis of symmetric Pauli words to get 128*2688*|X|^2 q_B.
    p = Counter()
    for i,r in enumerate([0,-3,25,8]):
        for j in range(2):
            lab = (i,j,int(i in (0,3)))
            for a in labels(lab):
                p[code(a)] += r*(1 if j else -1)
    z = {}
    for s in SYM:
        values = {sum(c*chi(v,a) for a,c in p.items()) for v in map(code,labels(s))}
        assert len(values)==1
        z[O,s,O] = values.pop()*(2 if s==O else 1)
    return {k: z.get(k,0) for k in KEYS}


def blocks():
    g = {k:Q(0) for k in KEYS}
    tests = []
    for deg,P,b,vals in CERT['blocks']:
        n = len(P)
        assert b>0 and len(vals)==n*(n+1)//2
        M = [[0]*n for _ in range(n)]
        k = 0
        for i in range(n):
            for j in range(i+1):
                M[i][j]=M[j][i]=vals[k]
                k += 1
        assert all(det([r[:j] for r in M[:j]])>0 for j in range(1,n+1))
        G = [r[:] for r in M]
        G[0][0] *= -1
        assert det([G[0][:1]])<0
        tests.append([deg,n])
        types = [s for s in SYM if sub(deg,s)]
        assert all(len(q)==len(types) for q in P)
        for key in KEYS:
            x,y,t = key
            if x not in types or y not in types:
                continue
            u,v = types.index(x),types.index(y)
            m = Q(sum(P[i][u]*M[i][j]*P[j][v] for i,j in product(range(n),repeat=2)),b)
            g[key] += m*prod(entry(*q) for q in zip(N,deg,x,y,t))
    return g,tests


def full_symmetrizer(z):
    # In the X^4 coefficient, the other two pair partitions give the same
    # character sum. The Y^2 word at each contribution is the product CD.
    rows=[]
    for k in KEYS:
        c,d=rep(*k)
        assert c in z and d in z and chi(c,d)==1 and pairing(c,d,z)==k
        r=Counter({k:32})
        for a in z:
            b=a^c^d
            if b in z:
                r[pairing(a,b,z)] += chi(a,d)
        rows.append([(i,f) for i,f in r.items() if f])
    return rows


def apply(m,w):
    return [sum(c*w[i] for i,c in r) for r in m]


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    z=universe()
    assert len(z)==2080 and len(KEYS)==167
    ranks=projections()
    g,n=blocks()
    t=target()
    assert [c for c in t.values() if c]==[10752,-5376,1120,-1120,224,-224]
    ideal=[k for k in KEYS if H in k[:2]]
    assert len(ideal)==len(CERT['ideal'])==12
    r={k:t[k]-g[k] for k in KEYS}
    for k,f in zip(ideal,CERT['ideal']):
        r[k]-=Q(f)
    scale=lcm(*(c.denominator for c in r.values()))
    w={i:int(x*scale) for i,x in r.items()}
    m=full_symmetrizer(z)
    assert any(w.values()) and not any(apply(m,w))
    assert any(apply(m,{i:t[i] for i in KEYS}))
    # A changed Pauli coefficient or a dropped frame equation is detected.
    w[KEYS[0]]+=1
    wrong1=sum(bool(x) for x in apply(m,w))
    assert wrong1
    w[KEYS[0]]-=1
    w[ideal[0]]+=int(Q(CERT['ideal'][0])*scale)
    wrong2=sum(bool(x) for x in apply(m,w))
    assert wrong2
    data=dict(normalized_corner=[8,35,21,0],positive_multiplier=128*2688,
              symmetric_axes=len(z),commuting_pair_orbits=len(KEYS),inclusion_projector_ranks=ranks,
              positive_gram_blocks=n,strict_leading_minors=sum(k for d,k in n),
              frame_terms=len(ideal),full_polarization_residual=0,
              control_violations=[wrong1,wrong2],
              controls=['negated Gram diagonal in every block','one unit in polarized table',
                        'first frame equation removed'],certificate=CERT)
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/07_sharp.json').write_text(json.dumps(data,indent=2)+'\n')
    print('07 upper vertex passed',ranks,len(n),data['strict_leading_minors'],wrong1,wrong2)


if __name__=='__main__':
    main()

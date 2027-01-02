#!/usr/bin/env python3
"""Rebuild the two calculations from pair.json. No third party packages."""
from collections import Counter, defaultdict
from functools import lru_cache
from hashlib import sha256
from itertools import permutations, product
import json
import os
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent
RECEIPT = ROOT / 'receipts/wave2k_t5k_receipt.json'
SHA = '445f9172f7791dac3f8583afd3f1bfc79459de5b2f7cfdcea86c4276f199a4e5'
SEEDS = ('blind-426-a', 'blind-426-b')
p = 13
X = tuple(1 << (5*i) for i in range(6))
M = sum(X)
ONE = {0: 1}
faults = []


def require(test, msg):
    if not test:
        raise ValueError(msg)


def reject(label, fn, msg):
    try:
        fn()
    except ValueError as err:
        require(str(err) == msg, f'{label} failed at wrong check: {err}')
        faults.append([label, msg])
        return
    raise AssertionError(label + ' undetected')


def digest(b):
    return sha256(b).hexdigest()


def sha(obj):
    return digest(json.dumps(obj, separators=(',', ':'), sort_keys=True).encode())


def e(m, i):
    return (m >> (5*i)) & 31


def unpack(m):
    return tuple(e(m, i) for i in range(6))


def pack(a):
    return sum(x*y for x, y in zip(a, X))


def terms(f):
    return [[*unpack(m), c] for m, c in sorted(f.items())]


def decode(rows, d=None):
    f = {}
    for t in rows:
        require(len(t) == 7 and all(0 <= a < 31 for a in t[:6])
                and 0 < t[-1] < p, 'term error')
        m = pack(t)
        require(m not in f and (d is None or sum(t[:6]) == d), 'degree or duplicate')
        f[m] = t[-1]
    return f


@lru_cache(None)
def mons(n, d):
    if d < 0:
        return ()
    if n == 1:
        return (d,)
    return tuple(m + i*X[n-1] for i in range(d+1) for m in mons(n-1, d-i))


def axpy(dst, src, c=1, shift=0):
    if c:
        for m, a in src.items():
            k = m+shift
            v = (dst.get(k, 0)+c*a) % p
            if v:
                dst[k] = v
            else:
                dst.pop(k, None)
    return dst


def times(*args):
    r = ONE
    for f in args:
        b = {}
        for k, a in f.items():
            axpy(b, r, a, k)
        r = b
    return r


def deriv(f, j):
    return {m-X[j]: a*e(m,j) % p for m,a in f.items() if a*e(m,j) % p}


def jacobian(fs):
    # Exterior product of the six gradient rows. Append a previously unused column.
    layer = {0: ONE}
    for f in fs:
        layer2 = defaultdict(dict)
        for j in range(6):
            g = deriv(f, j)
            if not g:
                continue
            for mask, v in layer.items():
                if not (mask >> j) & 1:
                    axpy(layer2[mask+(1 << j)], times(v, g),
                         (-1)**((mask >> (j+1)).bit_count()))
        layer = layer2
    return layer[63]


def matinv(a):
    n = len(a)
    r = [list(row)+[int(j == i) for j in range(n)] for i, row in enumerate(a)]
    d = 1
    for i in range(n):
        k = next((j for j in range(i, n) if r[j][i]), None)
        require(k is not None, 'singular matrix')
        if k != i:
            r[k], r[i] = r[i], r[k]
            d = -d
        d = d*r[i][i] % p
        s = pow(r[i][i], -1, p)
        r[i] = [a*s % p for a in r[i]]
        for k in range(n):
            if k != i and r[k][i]:
                r[k] = [(a-r[k][i]*b) % p for a,b in zip(r[k], r[i])]
    return [v[n:] for v in r], d


def change(f, a):
    # Multivariate Horner evaluation, independent of the solver's elementary changes.
    lin = [{x:v for x,v in zip(X,row) if v} for row in a]

    def horner(items, i):
        if i == 6:
            return {0:items[0][1]}
        bins = defaultdict(list)
        for m,c in items:
            bins[e(m,i)].append((m,c))
        f = {}
        for j in range(max(bins), -1, -1):
            if f:
                f = times(f, lin[i])
            if j in bins:
                axpy(f, horner(bins[j], i+1))
        return f

    return horner(f.items(), 0) if f else {}


def scramble(seed):
    for k in range(100):
        raw = sha256(f'{seed}/{k}'.encode()).digest()+sha256(f'{k}/{seed}'.encode()).digest()
        a = [[raw[i*6+j] % 13 for j in range(6)] for i in range(6)]
        try:
            _, d = matinv(a)
            if d != 1:
                return a
        except ValueError:
            pass
    raise AssertionError('no GL matrix')


def action(j, s):
    bit = 1 << (j//2)
    if bool(s & bit) != bool(j % 2):
        return 0, s
    return (-1)**((s & (bit-1)).bit_count()), s ^ bit


even, odd = [0,3,5,6], [1,2,4,7]


def template(src, dst):
    mat = [[0]*4 for _ in dst]
    for col, s in enumerate(src):
        for j in range(6):
            sign, t = action(j, s)
            if sign:
                mat[dst.index(t)][col] = sign*(j+1)
    return mat


Q = template(odd, even)
R = template(even, odd)


def sign(seq):
    return (-1)**sum(a>b for i,a in enumerate(seq) for b in seq[i+1:])


def supertrace_check():
    c = 0
    for order in permutations(range(6)):
        r = 0
        for s in range(8):
            v,t = (-1)**s.bit_count(),s
            for j in reversed(order):
                a,t = action(j,t)
                v *= a
            if s == t:
                r += v
        require(r == -sign(order), 'supertrace convention')
        c += sign(order)*r
    require(c == -720, 'exterior coefficient')
    return c


def check_mf(fs, F, q=Q, r=R):
    require(len(fs) == 6 and all(len({sum(unpack(m)) for m in f})==1 for f in fs),
            'inhomogeneous entries')
    pair_products = {}
    for a,b in ((q,r),(r,q)):
        for i,j in product(range(4), repeat=2):
            t = {}
            for k in range(4):
                x,y = a[i][k], b[k][j]
                if not x*y:
                    continue
                key = tuple(sorted((abs(x)-1,abs(y)-1)))
                if key not in pair_products:
                    pair_products[key] = times(fs[key[0]], fs[key[1]])
                axpy(t, pair_products[key], 1 if x*y>0 else -1)
            require(t == (F if i==j else {}), 'matrix identity')


def pivot_rows(rows):
    piv = {}
    for a in rows:
        while a:
            m = min(a)
            if m not in piv:
                piv[m] = axpy({},a,pow(a[m],-1,p))
                break
            axpy(a,piv[m],-a[m])
    return piv


class RingB:
    """Tensor with k[z4,z5]/(z4^5,z5^5). All other multiples use four variables."""
    def __init__(self,F):
        for j in (4,5):
            require(set(deriv(F,j)) == {5*X[j]}, 'Fermat factors')
        self.ds = [deriv(F,i) for i in range(4)]
        self.nf = {}
        self.free = {}
        for d in range(18):
            piv = pivot_rows(axpy({},f,1,a) for a in mons(4,d-5) for f in self.ds)
            self.free[d] = []
            for m in reversed(mons(4,d)):
                if m not in piv:
                    self.nf[m] = {m:1}
                    self.free[d].append(m)
                else:
                    r = {}
                    for n,c in piv[m].items():
                        if n != m:
                            axpy(r,self.nf[n],-c)
                    self.nf[m] = r
        sizes = [len(self.free[d]) for d in range(18)]
        require(sizes == [1,4,10,20,35,52,68,80,85,80,68,52,35,20,10,4,1,0],
                'four-variable Hilbert function')

    def basis(self,d):
        return [m+i*X[4]+j*X[5] for i,j in product(range(5),repeat=2)
                for m in self.free.get(d-i-j,[])]

    def normal(self,f,shift=0):
        a = {}
        nf = self.nf
        for m,c in f.items():
            m += shift
            if (m>>25) < 5 and (m>>20 & 31) < 5:
                n = m & (X[4]-1)
                if n in nf:
                    axpy(a,nf[n],c,m-n)
                else:
                    require(sum(unpack(n))>17,'missing normal form')
        return a

    def multiplication(self,f):
        # Rows indexed by the input monomials, columns by the output monomials.
        target = self.basis(18)
        f = self.normal(f)
        return [bytes(r.get(n,0) for n in target)
                for m in self.basis(6) for r in [self.normal(f,m)]]


def rank13(rows):
    # Use base 2^16 and nonnegative multiples. Each pivot row is reduced
    # before storing. Each slot stays below 13 + 426*12*12 < 65536.
    piv = {}
    for row in rows:
        n = int.from_bytes(b''.join(bytes((a,0)) for a in row), 'little')
        j = 0
        while n:
            a = (n & 65535) % 13
            if a:
                if j not in piv:
                    v = pow(a,-1,13)
                    piv[j] = sum(((n >> (16*k) & 65535)*v%13) << (16*k)
                                 for k in range(len(row)-j))
                    break
                n += (13-a)*piv[j]
            j += 1
            n >>= 16
    return len(piv)


def rank_tests(H,samples,ring):
    require(rank13(H)==426, 'rank 426')
    result = {}
    for typ,(idx,c,J) in samples.items():
        K = ring.multiplication(J)
        ranks = [426]
        for t in range(1,13):
            ranks.append(rank13([bytes((a-t*b)%13 for a,b in zip(r,s)) for r,s in zip(H,K)]))
        result[typ] = dict(atom_index=idx, rank_J=rank13(K), ranks_by_c=ranks,
                           weight=c, deletion_rank=ranks[c%13])
    return result


def wire(pair):
    return ''.join(str(len(f))+'\n'+''.join(' '.join(map(str,t))+'\n' for t in terms(f))
                   for f in pair).encode()


def solve(binary, pair):
    proc = subprocess.run([binary], input=wire(pair),capture_output=True,check=False)
    require(proc.returncode==0, 'blind solver: '+proc.stderr.decode())
    return json.loads(proc.stdout)


def main_B(binary):
    raw = (ROOT/'pair.json').read_bytes()
    require(digest(raw)==SHA,'input digest')
    F,P = [decode(a,d) for a,d in zip(json.loads(raw),(6,12))]
    tests = []
    for i,seed in enumerate(SEEDS):
        G = scramble(seed)
        pair = [change(v,G) for v in (F,P)]
        sol = solve(binary,pair)
        if not i:
            extra = subprocess.run([binary],input=wire(pair)+b'1\n',capture_output=True)
            require(extra.returncode==1 and b'extra input' in extra.stderr,'trailing input accepted')
            faults.append(['B append extra input','extra input'])
            shifted = axpy(pair[1].copy(),deriv(pair[0],2),1,7*X[3])
            require(solve(binary,[pair[0],shifted])==sol,'Jacobian shift changed answer')
            damaged = axpy(pair[1].copy(),{2*M:1})
            miss = subprocess.run([binary],input=wire([pair[0],damaged]),capture_output=True)
            require(miss.returncode==1 and b'target outside span' in miss.stderr,
                    'target corruption undetected')
            faults.append(['B add squared product to scrambled target','target outside span'])
            fermat = [[int(j==k) for j in range(6)] for k in range(6)]
            reject('B replace cubic by Fermat in the squares',lambda:check_no_plane(fermat),
                   'binary line image')
        E,back = sol['E'],sol['inverse_E']
        invE,d = matinv(E)
        require((invE,d)==(back,sol['det_E']), 'returned GL')
        f,t = (change(v,E) for v in pair)
        cubics = sol['cubic_rows']
        matinv(cubics)
        built = {}
        for row in cubics:
            quad = {2*x:c for x,c in zip(X,row) if c}
            axpy(built,times(quad,quad,quad))
        require(built==f,'square and cube reconstruction')
        require(sol['reflections_by_hessian_rank']=={'1':2,'2':6,'3':1,'4':3},
                'reflection counts')
        require(sol['planes_by_splits']==[144,198,63] and sol['character_rank']==199,
                'plane or character count')
        ring = RingB(f)
        dims = [len(ring.basis(k)) for k in (6,12,18)]
        require(dims==[426,1751,426], 'Hilbert dimensions')
        total,samples,cnt = {},{},Counter()
        for k,atom in enumerate(sol['atoms']):
            a = [decode(g) for g in atom['entries']]
            check_mf(a,f)
            typ = ''.join(str(sum(unpack(next(iter(g))))) for g in a[::2])
            require(typ in ('112','122'), 'wrong type')
            cnt[typ] += 1
            J = axpy({},jacobian(a),pow(d,-1,13))
            w = atom['weight']
            require(0<abs(w)<=6,'coefficient')
            if typ not in samples:
                samples[typ] = (k,w,J)
            axpy(total,J,w)
            if not i and not k:
                bad = [u[:] for u in Q]
                bad[0][0] *= -1
                reject('B flip matrix entry',lambda:check_mf(a,f,bad),'matrix identity')
        def verify_sum(v):
            require(not ring.normal(axpy(v.copy(),t,-1)),'character mismatch')
        verify_sum(total)
        H = ring.multiplication(t)
        require(rank13(H)==426,'rank 426')
        test = dict(seed=seed,G=G,blind_sha256=digest(wire(pair)),input_sizes=list(map(len,pair)),
                    result=sol,types=dict(cnt),dimensions=dims,rank=426,
                    H_sha256=digest(b''.join(H)),residual_support=0,
                    plane_free=check_no_plane(cubics))
        if not i:
            test['jacobian_shift_same_output'] = True
            test['pencils'] = rank_tests(H,samples,ring)
            reject('B increment first weight',lambda:verify_sum(axpy(total.copy(),samples['112'][2])),
                   'character mismatch')
            require(d!=1, 'select nontrivial determinant')
            reject('B omit determinant',lambda:verify_sum(axpy({},total,d)),'character mismatch')
            def check_rank(rows):
                require(rank13(rows)==426,'rank 426')
            reject('B duplicate multiplication row',lambda:check_rank(H[:-1]+[H[0]]),'rank 426')
        tests.append(test)
        print(seed,dict(cnt),'rank 426, residual zero',flush=True)
    return tests


# Univariate arithmetic for the geometric plane test.
def trim(f):
    while f and not f[-1]:
        f.pop()
    return f


def pmul(a,b):
    t = [0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            t[i+j] = (t[i+j]+x*y) % p
    return trim(t)


def pgcd(a,b):
    while b:
        r = a[:]
        while len(r)>=len(b):
            c = r[-1]*pow(b[-1],-1,p) % p
            for j in range(1,len(b)+1):
                r[-j] = (r[-j]-c*b[-j]) % p
            trim(r)
        a,b = b,r
    return [(x*pow(a[-1],-1,p))%p for x in a]


def interpolate(ys):
    t = [0]*len(ys)
    for i,y in enumerate(ys):
        h = [y]
        for j in range(len(ys)):
            if j!=i:
                v = pow(i-j,-1,p)
                h = pmul(h,[-j*v,v])
        for j,v in enumerate(h):
            t[j] = (t[j]+v)%p
    return trim(t)


def check_no_plane(rows):
    C = [r[:4] for r in rows if any(r[:4])]
    require(len(C)==4 and all(not any(r[4:]) for r in rows if any(r[:4])),
            'cubic surface split')
    inv,_ = matinv(C)
    roots = [a for a in range(13) if a**3%13==1]
    records = []
    for j,r,t in product((1,2,3),roots,roots):
        k,l = [a for a in (1,2,3) if a!=j]
        # U0=a-x, Uj=x/r, Uk=b-y, Ul=y/t, with a=b=0 the line.
        line = [(w[0],w[k],(w[j]*pow(r,-1,13)-w[0])%13,
                 (w[l]*pow(t,-1,13)-w[k])%13) for w in inv]
        directions = {(1,d*pow(c,-1,13)%13) if c else (0,1)
                      for _,_,c,d in line if c or d}
        require(len(directions)>2,'binary line image')
        # Twice the residual conic matrix in coordinates h,x,y for a=A h, b=B h.
        # l^t adj(Q) l tests tangency including a zero restriction.
        def tangencies(A,B):
            u,v,w,x,y = 2*(A**3+B**3),-3*A*A,-3*B*B,6*A,6*B
            out = []
            for m,n,c,d in line:
                z = m*A+n*B
                out.append((x*y*z*z+(u*y-w*w)*c*c+(u*x-v*v)*d*d
                            -2*v*y*z*c-2*w*x*z*d+2*v*w*c*d)%13)
            return out
        values = [tangencies(1,s) for s in range(13)]
        gcd = []
        for seq in zip(*values):
            f = interpolate(seq[:9])
            require(all(sum(c*s**i for i,c in enumerate(f))%13==seq[s] for s in range(13)),
                    'pencil interpolation')
            gcd = pgcd(gcd,f)
        infinity = tangencies(0,1)
        require(gcd==[1] and any(infinity),'conic not excluded')
        records.append([j,r,t,len(directions),gcd,infinity])
    require(len(records)==27, 'line count')
    return records


# The Jacobian relations at the Dwork point are binomials. Find the entire
# degree-12 quotient using weighted connected components, including zero components.
def dwork(psi):
    adj = {m:[] for m in mons(6,12)}
    rels = []
    for a in mons(6,7):
        for x in X:
            i,j = a+5*x,a+M-x
            adj[i].append((j,pow(psi,-1,p)))
            adj[j].append((i,psi))
            rels.append((i,j))
    nf = {}
    free = []
    for m in adj:
        if m in nf:
            continue
        stack = [m]
        vals = {m:1}
        zero = False
        while stack:
            a = stack.pop()
            for b,c in adj[a]:
                v = vals[a]*c%p
                if b in vals:
                    zero |= vals[b]!=v
                else:
                    stack.append(b)
                    vals[b] = v
        bases = [a for a in vals if max(unpack(a))<5]
        require(len(bases)==int(not zero),'binomial component basis')
        if zero:
            nf.update({a:(0,0) for a in vals})
        else:
            b = bases[0]
            free.append(b)
            nf.update({a:(b,c*pow(vals[b],-1,p)%p) for a,c in vals.items()})
    require(len(free)==1751 and len(nf)==6188 and len(rels)==4752,'Dwork dimensions')
    for i,j in rels:
        require(nf[i][0]==nf[j][0] and nf[i][1]==psi*nf[j][1]%p,'Jacobian relation')
    require(nf[2*M]==(2*M,1),'Dwork normalization')
    for i,(a,c) in nf.items():
        for j in range(5):
            def swap(k):
                return k+(e(k,j)-e(k,j+1))*(X[j+1]-X[j])
            require(nf[swap(i)]==(swap(a),c),'permutation equivariance')
    dims = len({tuple(sorted(unpack(a))) for a in free})
    require(dims==18,'S6 orbit count')
    return nf,dims


def normal_a(f,nf):
    r = {}
    for a,c in f.items():
        b,d = nf[a]
        axpy(r,{b:d},c)
    return r


def certificate_A(fs,psi,beta):
    # Dual vector in degree six. On Y-degree 3j substitute beta and multiply
    # the remaining X polynomial by (psi*u)^j before the ternary evaluation.
    weights = {(0,0,6):-8,(0,2,4):-2,(2,2,2):1}
    def dual(m):
        a,b,c,i,j,k = unpack(m)
        s,l = divmod(i+j+k,3)
        if l:
            return 0
        t = weights.get(tuple(sorted((a+s,b+s,c+s))),0)
        return t*psi**s*beta[0]**i*beta[1]**j*beta[2]**k % p
    vals = {a:dual(a) for a in mons(6,6) if dual(a)}
    require(vals[M]==psi,'dual value')
    rows = [axpy({},f,1,m) for f in fs for m in mons(6,6-sum(unpack(next(iter(f)))))]
    require(all(sum(c*vals.get(m,0) for m,c in r.items())%p==0 for r in rows),
            'dual annihilation')
    base = len(pivot_rows([r.copy() for r in rows]))
    plus = len(pivot_rows(rows+[{M:1}]))
    require(plus==base+1,'homotopy test')
    return dict(dual=terms(vals),value=vals[M],row_count=len(rows),rank=base,augmented_rank=plus)


def swap34(f):
    return {m+(e(m,3)-e(m,4))*(X[4]-X[3]):c for m,c in f.items()}


def check_projection(J):
    proj = {m:c for m,c in J.items() if len({a%6 for a in unpack(m)[3:]})==1}
    require(not proj,'sixth-root projection')


def check_pullback(q,b,psi,nf,symmetric):
    # Every possible top form of weight 18 on the target of pi has a
    # polynomial coefficient of weight 6. Include the entire coefficient space.
    u,v = sum(X[:3]),sum(X[3:])
    j = jacobian([{x:1} for x in X[:3]]+[{v:1},q,b])
    require(j and all(sum(unpack(m))==6 for m in j),'pullback determinant')
    check_projection(j)
    cols = []
    for i,k,l in product(range(3),range(4),range(2)):
        for m in mons(3,6-3*i-2*k-4*l):
            col = times(j,{m+i*v:1},*([q]*k+[b]*l))
            reduced = normal_a(col,nf)
            expected = {} if k+l else normal_a(axpy({},j,psi**i,m+i*u),nf)
            require(reduced==expected,'adjugate substitution')
            require(reduced.get(2*M,0)==0,'pullback projection')
            if symmetric:
                require(swap34(col)==axpy({},col,-1),'pullback alternation')
            cols.append(reduced)
    dim = len(pivot_rows(cols))
    require(dim==19,'pullback image rank')
    return dict(determinant=terms(j),coefficients_tested=len(cols),
                image_rank=dim,projected_rank=0,odd_stabilizer=symmetric)


def main_A():
    global p
    p = 97
    psi = 5*pow(3,-1,p)%p
    require(pow(psi,6,p)!=1,'Dwork singular')
    nf,dims = dwork(psi)
    F = {6*x:1 for x in X}
    F[M] = p-10
    u = sum(X[:3])
    v = M-u
    # Three odd cubics in the first triple and one mixed cubic.
    a,b,c = [{x+2*y:(1 if x==y else p-2) for y in X[:3]} for x in X[:3]]
    h = {v:10,u:-10*psi%p}
    I = 22  # sqrt(-1)
    require(I*I%p==p-1, 'square root')
    cubics = [axpy(a.copy(),b,I),axpy(a.copy(),b,-I),
              axpy(c.copy(),h,I),axpy(c.copy(),h,-I)]
    def q(y,z):
        return {2*X[3]:1,2*X[4]:y,2*X[5]:z}
    S,L,N = q(1,1), q(35,61), q(61,35)
    examples = []
    for name,q1,q2,beta in [('symmetric',S,times(L,N),(1,35,61)),
                            ('cyclic',L,times(S,N),(1,1,1))]:
        fs = cubics+[q1,q2]
        check_mf(fs,F)
        cert = certificate_A(fs,psi,beta)
        # Minimal cubic generators restrict independently after killing
        # the support of the unique quadratic. q1 has rank 3 there.
        r = len(pivot_rows([{m:t for m,t in f.items() if m<X[3]} for f in cubics]))
        require(r==4 and len(q1)==3,'ternary split test')
        J = jacobian(fs)
        Jbar = normal_a(J,nf)
        require(bool(Jbar),'trivial character')
        require(all(sum(unpack(m)[3:])==6 for m in J),'bidegree')
        check_projection(J)
        require(Jbar.get(2*M,0)==0,'Dwork character')
        syms = {}
        for m,t in Jbar.items():
            a0 = tuple(sorted(unpack(m)))
            syms[a0]=(syms.get(a0,0)+t)%p
        orbits = [[*a0,t] for a0,t in sorted(syms.items()) if t]
        if name=='symmetric':
            require(all(swap34(f)==f for f in fs) and swap34(J)==axpy({},J,-1)
                    and not orbits,'odd stabilizer')
            reject('A change mixed cubic',lambda:check_mf(fs[:2]+[axpy(fs[2].copy(),{u:1})]+fs[3:],F),
                   'matrix identity')
            reject('A insert product in ideal',lambda:certificate_A(fs+[{M:1}],psi,beta),
                   'dual annihilation')
            reject('A add invariant monomial',lambda:check_projection(axpy(J.copy(),{2*M:1})),
                   'sixth-root projection')
        maps = check_pullback(q1,q2,psi,nf,name=='symmetric')
        if name=='cyclic':
            require(orbits == [[0,0,2,2,4,4,22],[0,2,2,2,2,4,41]],'S6 ambiguity witness')
        examples.append(dict(name=name,pullback=maps,entries=[terms(f) for f in fs],beta=beta,ideal=cert,
                             cubic_restriction_rank=r,character=terms(J),normal_form=terms(Jbar),
                             nonzero_orbit_sums=orbits,Dwork_value=0))
        print('A',name,'ideal ranks',cert['rank'],cert['augmented_rank'],'J terms',len(Jbar),
              'S6 orbit sums',orbits,flush=True)
    return dict(field=p,psi=psi,psi6=pow(psi,6,p),S6_invariant_dimension=dims,
                full_invariant_dimension=1,normalization=1,degree12_relations=4752,
                normal_form_sha256=sha(nf),examples=examples)


def main():
    global p
    p = 13
    convention = dict(Q=Q,R=R,even=even,odd=odd,
                      entry_order=['f1','b1','f2','b2','f3','b3'],
                      STr_exterior_over_det=supertrace_check())
    with tempfile.TemporaryDirectory() as temp:
        binary = Path(temp)/'blind'
        subprocess.run(['c++','-std=c++20','-O3',str(ROOT/'blind.cpp'),'-o',str(binary)],
                       env=dict(os.environ,TMPDIR=temp),check=True,cwd=ROOT)
        tests = main_B(binary)
    a = main_A()
    geometric = [{k:t['result'][k] for k in ('reflections_by_hessian_rank','cubic_rows',
                  'planes_by_splits','character_rank')} | dict(seed=t['seed'],
                  line_pencils=t.pop('plane_free')) for t in tests]
    out = {'format':'wave2k_t5k_v1','term_encoding':'six exponents then coefficient',
           '[T1]':dict(matrices=convention), '[T2]':a,
           '[T3]':dict(field=13,projective_directions=402234,candidates=648,tests=geometric),
           '[T4]':dict(field=13,pair_sha256=SHA,trials=tests), 'rejected_faults':faults}
    RECEIPT.parent.mkdir(exist_ok=True)
    rebuilt = (json.dumps(out,sort_keys=True,separators=(',',':'))+'\n').encode()
    if RECEIPT.exists():
        require(RECEIPT.read_bytes()==rebuilt,'receipt differs from deterministic rebuild')
    else:
        RECEIPT.write_bytes(rebuilt)
    print('PASS',len(faults),'faults rejected. Receipt SHA256',digest(rebuilt))


if __name__=='__main__':
    main()

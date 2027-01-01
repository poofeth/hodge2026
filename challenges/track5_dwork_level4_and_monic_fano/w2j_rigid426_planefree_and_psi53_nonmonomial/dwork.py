"""Nonmonomial Koszul examples for the Dwork sextic and checks for the obstructions."""
from itertools import permutations
from algebra import X, PARITY, inc, mul, lin, inverse, require, jacdet


def functional(p):
    r = 5*pow(3,-1,p) % p
    six = [6 << (5*i) for i in range(6)]
    return {2*PARITY: 1, **{a+PARITY: r for a in six},
            **{a+b: r*r % p for a in six for b in six}}


def value(f, l, p):
    return sum(c*l.get(a,0) for a,c in f.items()) % p


def dwork(p):
    return {**{6 << (5*i): 1 for i in range(6)}, PARITY: (-10) % p}


def dense_data(p):
    def tri(i):
        a,b,c = [2 << (5*j) for j in range(i,i+3)]
        q = {a:1,b:1,c:1}
        r = {2*a:1,2*b:1,2*c:1,a+b:p-1,a+c:p-1,b+c:p-1}
        return q,r,{(a+b+c)//2:1}
    a,b,m = tri(0)
    c,d,n = tri(3)
    l = [lin([pow(j,i,p) for j in range(1,7)],X,p) for i in range(4)]
    g = lin([3,-1,1,1], [m,n,mul(l[0],a,p),mul(l[1],c,p)], p)
    old_h = lin([1,-3],[m,n],p)
    h = lin([1,1,1],[old_h,mul(l[2],a,p),mul(l[3],c,p)],p)
    b = lin([1,-1,-1],[b,mul(l[0],old_h,p),mul(l[2],g,p)],p)
    d = lin([1,-1,-1],[d,mul(l[1],old_h,p),mul(l[3],g,p)],p)
    forms = [a,b,c,d,g,h]
    # D = sum g_i wedge_i + h_i contract_i. Contracting coefficients
    # of H pair with wedge coefficients of D, and conversely.
    coeff = [{},lin([-3,1],[l[0],l[2]],p),{},lin([-3,1],[l[1],l[3]],p),
             {0:p-1},{0:3}]
    hty = [lin([pow(8,-1,p)],[mul(v,n,p)],p) for v in coeff]
    return forms,hty


def koszul(forms, p):
    # Rows and columns list even masks in increasing order, then odd masks.
    ids = sorted(range(8),key=lambda t:t.bit_count()%2)
    d = [[{} for _ in ids] for _ in ids]
    for j,s in enumerate(ids):
        for k in range(3):
            bit = 1 << k
            sign = (-1)**((s & (bit-1)).bit_count())
            f = forms[2*k+int(bool(s & bit))]
            d[ids.index(s ^ bit)][j] = lin([sign],[f],p)
    return d


def mm(a,b,p):
    def dot(r,c):
        d = {}
        for x,y in zip(r,c,strict=True):
            if x and y:
                inc(d,mul(x,y,p),1,p)
        return d
    return [[dot(r,c) for c in zip(*b)] for r in a]


def dense(forms, p):
    # Even and odd bases are changed separately.
    v = [[[pow(i,j,p) for j in range(4)] for i in range(start,start+4)]
         for start in (1,5)]
    def block(ab):
        return [[{0:ab[i//4][i%4][j%4]} if i//4 == j//4 and ab[i//4][i%4][j%4]
                 else {} for j in range(8)] for i in range(8)]
    return mm(mm(block(v),koszul(forms,p),p),block([inverse(a,p) for a in v]),p)


def check_square(d,p):
    sq = mm(d,d,p)
    f = dwork(p)
    require(all(v == (f if i == j else {}) for i,r in enumerate(sq)
                for j,v in enumerate(r)), 'D squared')


def check_homotopy(d,h,p):
    dh,hd = mm(d,h,p),mm(h,d,p)
    require(all(inc(v,hd[i][j],1,p) == ({PARITY:1} if i == j else {})
                for i,r in enumerate(dh) for j,v in enumerate(r)), 'homotopy')


def supertrace_constant():
    # All 6! orders on the exterior algebra, computed with integer signs.
    total = 0
    for order in permutations(range(6)):
        invs = sum(a > b for i,a in enumerate(order) for b in order[i+1:])
        for start in range(8):
            s = start
            sign = (-1)**(invs+start.bit_count())
            for k in reversed(order):
                bit = 1 << (k//2)
                if bool(s & bit) != bool(k%2):
                    break
                sign *= (-1)**((s & (bit-1)).bit_count())
                s ^= bit
            else:
                require(start == s, 'exterior trace')
                total += sign
    require(total == -720, 'trace sign')
    return total


def check_group(p):
    # In 64 F, the pure B^3 and mixed B^2 a^2 coefficients are 2 and 30.
    # Work with 32 F instead. Subtract 8 B0 B1 B2 from it.
    roots = [t for t in range(1,p) if pow(t,3,p)==1]
    require(len(roots)==3,'roots of unity')
    ranks = []
    for t in roots:
        v = [1,t,t*t % p]
        require((sum(x**3 for x in v)-3*v[0]*v[1]*v[2]) % p == 0, 'cubic slice')
        diag = []
        for i in range(3):
            yz = v[(i+1)%3]*v[(i+2)%3]
            require((3*v[i]**2-3*yz) % p == 0, 'linearized Hesse identity')
            diag.append((15*v[i]**2-5*yz) % p)
        require(all(diag), 'quadratic rank')
        ranks.append(sum(c != 0 for c in diag))
    return ranks


def certify(p, constant):
    forms,hty = dense_data(p)
    d,h = dense(forms,p),dense(hty,p)
    check_square(d,p)
    check_homotopy(d,h,p)
    l = functional(p)
    j = jacdet(forms,p)
    require(j and len(l)==28 and value(j,l,p)==0, 'Dwork trace')
    calib = [{3 << (5*i):1} for i in range(6)]
    control = constant*value(jacdet(calib,p),l,p) % p
    require(control == constant*3**6 % p != 0, 'nonzero lambda control')
    counts = [len(d[i][j]) for i in range(8) for j in range(8) if i//4 != j//4]
    require(min(counts)>1,'dense entries')
    return dict(field=p, nonzero_blocks_entries=len(counts), min_terms=min(counts),
                max_terms=max(counts), determinant_terms=len(j), lambda_trace=0,
                lambda_control=control, group_slice_ranks=check_group(p))

#!/usr/bin/env python3
"""Replay exact calculations, including controls. Requires Python 3.10+ and C++20."""
import argparse
import copy
import json
import os
from pathlib import Path
import subprocess
import tempfile
from itertools import combinations

from algebra import (X, PARITY, branch, catalecticant, coords, deriv, det, equations,
                     inc, inverse, jacdet, moment, mons, mul, pack, planes, proj,
                     rank, require, rref, sextic, terms, trace)
from dwork import (certify, check_homotopy, check_square, dense, dense_data,
                   functional, supertrace_constant, value)
from geometry import geometric_certificate, line_counts, pencil, smooth

ROOT = Path(__file__).resolve().parent
RECEIPT = ROOT / 'receipts/wave2j_t5j_receipt.json'
A = [[0,1,1,1],[1,3,0,9],[1,3,1,0],[1,9,9,0]]
SURFACES = [
    {'pairs': [[0,4,1],[1,5,3],[2,3,1]],'split': [[0,5,7]],'change': [[0,1,1],[0,0,1],[1,0,0]]},
    {'pairs': [[0,1,3],[2,3,3],[4,5,3]],'split': [[1,2,6],[4,5,7]],'change': [[4,3,0],[0,0,1],[0,1,0]]},
    {'pairs': [[0,2,1],[1,5,9],[3,4,9]],'split': [[2,5,8]],'change': [[1,3,0],[0,0,1],[0,1,0]]},
    {'pairs': [[0,2,1],[1,4,9],[3,5,3]],'split': [[2,4,5]],'change': [[1,3,0],[0,0,1],[0,1,0]]},
    {'pairs': [[0,1,3],[2,4,3],[3,5,1]],'split': [[1,5,11],[2,4,6]],'change': [[1,0,9],[1,1,0],[0,0,1]]},
    {'pairs': [[0,2,9],[1,4,9],[3,5,9]],'split': [[3,4,7]],'change': [[1,9,0],[0,0,1],[0,1,0]]},
    {'pairs': [[0,4,1],[1,3,3],[2,5,3]],'split': [[1,4,5]],'change': [[1,3,0],[0,0,1],[0,1,0]]},
    {'pairs': [[0,3,3],[1,2,1],[4,5,1]],'split': [[0,3,11],[4,5,5]],'change': [[9,4,0],[0,0,1],[0,1,0]]},
    {'pairs': [[0,1,3],[2,5,3],[3,4,1]],'split': [[1,4,11],[2,5,6]],'change': [[1,0,9],[1,1,0],[0,0,1]]},
    {'pairs': [[0,3,1],[1,2,1],[4,5,9]],'split': [[0,3,5],[4,5,2]],'change': [[1,10,0],[0,0,1],[0,1,0]]},
    {'pairs': [[0,4,9],[1,2,1],[3,5,1]],'split': [[0,5,5],[3,4,2]],'change': [[0,1,1],[1,9,0],[0,0,1]]},
    {'pairs': [[0,5,1],[1,4,9],[2,3,1]],'split': [[0,4,2]],'change': [[0,1,1],[0,0,1],[1,0,0]]},
    {'pairs': [[0,2,9],[1,5,3],[3,4,9]],'split': [[3,5,8]],'change': [[1,9,0],[0,0,1],[0,1,0]]},
    {'pairs': [[0,2,1],[1,3,9],[4,5,9]],'split': [[0,1,8],[4,5,11]],'change': [[1,4,0],[0,0,1],[0,1,0]]},
]


def compile_cpp(directory):
    exe = Path(directory) / 'quotient'
    subprocess.run([os.getenv('CXX','c++'), '-std=c++20','-O3','-pthread',
                    str(ROOT/'quotient.cpp'),'-o',str(exe)],check=True, cwd=ROOT)
    return exe


def direct(exe,f,pol):
    records = []
    for form in [f,pol]:
        records.append(str(len(form)))
        records.extend(' '.join(map(str,row)) for row in terms(form))
    result = subprocess.run([str(exe)],input='\n'.join(records)+'\n',text=True,
                            check=True,capture_output=True)
    r,n,*dimensions = map(int,result.stdout.split())
    require(dimensions == [68,52,35,20,10,4,1,0,0] and n == 426, 'quotient dimensions')
    return dict(rank=r, target_dim=n, block_dims_10_to_18=dimensions)


def jacobian_check(f,values):
    # Test every partial against all 792 degree-seven monomials.
    rows = []
    m = list(map(pack,mons(6,6)))
    for i in range(6):
        d = deriv(f,i)
        for v in mons(6,7):
            u = pack(v)
            require(sum(c*values.get(t+u,0) for t,c in d.items()) % 13 == 0,
                    'Jacobian annihilation')
        for x in X:
            w = mul(x,d)
            rows.append([w.get(a,0) for a in m])
    require(rank(rows)==36,'Jacobian rank')


def surface_data(u,t,s):
    eq = equations(u,s)
    selected = s['split']
    require(len({x for i,j,c in selected for x in (i,j)})==2*len(selected),
            'splits must be disjoint for this certificate')
    v = branch(A,s['pairs'])
    # After eliminating x_i in each chosen split the other square roots are independent.
    rows = [proj(row) for k,row in enumerate(v) if all(k!=i for i,j,c in selected)]
    require(None not in rows and len(set(rows))==len(rows), 'repeated branch form')
    triples = [det(list(w)) for w in combinations(rows,3)]
    require(any(triples),'base projection')
    kind = [1]*len(selected) + [2]*(3-len(selected))
    require((kind==[1,2,2] and all(triples)) or
            (kind==[1,1,2] and triples.count(0)<=1), 'surface type')
    cls = jacdet(eq)
    v = moment(t,cls)
    r = rank(catalecticant(v))
    require(r == {1:54,2:32}[len(selected)], 'individual rank')
    data = dict(**s, type=kind, coefficient=1, rank=r, zero_minors=triples.count(0),
                g=[terms(q) for q in eq[::2]])
    return data,cls


def intersections(f,t,classes):
    # In Hessian units a disjoint pair has pairing deg(S_i) deg(S_j) / 5^6.
    h = jacdet([deriv(f,i) for i in range(6)])
    hval = sum(t.get(a,0)*x for a,x in h.items()) % 13
    require(hval!=0,'Hessian trace')
    norm = hval*pow(5,-6,13) % 13
    count = 0
    for i,s in enumerate(SURFACES):
        v = moment(t,classes[i])
        k = len(s['split'])
        self_pair = sum(x*v.get(a,0) for a,x in classes[i].items()) % 13
        require(self_pair == -norm*5**k*8**(3-k) % 13, 'self pairing')
        for j in range(i):
            b = SURFACES[j]
            rows = [[int(l==u)+w*int(l==z) for l in range(6)]
                    for u,z,w in s['pairs']+b['pairs']]
            if len(rref(rows,6)[1])==6:
                cross = sum(x*v.get(a,0) for a,x in classes[j].items()) % 13
                deg = 2**(6-k-len(b['split']))
                require(cross==norm*deg % 13,'disjoint pairing')
                count += 1
    require(count==51,'disjoint count')
    return dict(hessian=hval, disjoint_pairs_checked=count, self_pairs_checked=len(classes))


def reject(why,fn):
    try:
        fn()
    except ValueError as e:
        require(str(e)==why,'wrong rejection '+str(e))
        return why
    raise RuntimeError('fault accepted '+why)


def controls(exe,u,f,pol,classes,t,values):
    faults = []
    forms,hty = dense_data(31)
    d = dense(forms,31)
    corrupt = copy.deepcopy(d)
    inc(corrupt[0][4],{0:1},1,31)
    faults.append(reject('D squared',lambda:check_square(corrupt,31)))
    h = dense(hty,31)
    inc(h[4][0],{0:1},1,31)
    faults.append(reject('homotopy',lambda:check_homotopy(d,h,31)))
    l = functional(31)
    bad_j = inc(jacdet(forms,31),{2*PARITY:1},1,31)
    faults.append(reject('zero lambda',lambda:require(value(bad_j,l,31)==0,'zero lambda')))
    bad = copy.deepcopy(A)
    bad[0] = [1,1,1,1]
    faults.append(reject('coordinate vertex',lambda:smooth(bad)))
    identity = [[int(i==j) for i in range(4)] for j in range(4)]
    faults.append(reject('line image',lambda:line_counts(identity)))
    # Four tangent hyperplanes to the residual conic at [1,1] in the first pencil.
    tangents = [[0,1,0,6],[0,1,0,11],[0,1,1,2],[1,0,0,6]]
    faults.append(reject('conic finite parameter',lambda:pencil(tangents,next(planes(4)))))
    bad_s = copy.deepcopy(SURFACES[0])
    bad_s['split'][0][2] += 1
    faults.append(reject('false linear split',lambda:equations(u,bad_s)))
    bad_v = inc(values.copy(),{12:1})
    faults.append(reject('Jacobian annihilation',lambda:jacobian_check(f,bad_v)))
    dropped = inc(pol.copy(),classes[0],-1)
    r = direct(exe,f,dropped)['rank']
    require(r == rank(catalecticant(moment(t,dropped))) < 426, 'deletion check')
    faults.append(reject('full rank',lambda:require(r==426,'full rank')))
    deletions = [r]+[direct(exe,f,inc(pol.copy(),c,-1))['rank'] for c in classes[1:]]
    require(max(deletions)<426,'single deletions')
    return dict(rejections=faults, single_deletion_ranks=deletions)


def replay(exe):
    const = supertrace_constant()
    a = [certify(p,const) for p in (31,61,67,73)]
    slice_ranks = [[d['field'],d.pop('group_slice_ranks')] for d in a]
    print('[T1] Even group coefficient checks passed at four primes')
    print('[T2] Dense matrices, homotopy and trace controls passed')
    geo = geometric_certificate(A)
    print('[T3] Smoothness, 27 lines and 27 conic pencils passed')
    u = coords(A)
    f = sextic(u)
    t = trace(A)
    pol = {}
    surfaces,classes = [],[]
    for s in SURFACES:
        data,cls = surface_data(u,t,s)
        surfaces.append(data)
        classes.append(cls)
        inc(pol,cls)
    values = moment(t,pol)
    jacobian_check(f,values)
    r = rank(catalecticant(values))
    q = direct(exe,f,pol)
    require(q['rank']==r==426,'full rank')
    print('[T4] Direct rank',q['rank'],'and residue rank',r)
    tests = controls(exe,u,f,pol,classes,t,values)
    print(len(tests['rejections']),'planted faults rejected. Deleting S1 gives rank',
          tests['single_deletion_ranks'][0])
    return {'format':1, 'term_encoding':'x0 through x5 exponents followed by coefficient',
            '[T1]':{'group':'even pair flips and cyclic block rotation',
                    'fields_and_slice_ranks':slice_ranks},
            '[T2]':{'exterior_sign_factor':const,'dense_tests':a},
            '[T3]':{'field':13,'A':A,'M':inverse(A),'sextic':terms(f),**geo},
            '[T4]':{'surfaces':surfaces, 'P_target':terms(pol), 'trace_top':terms(t),
                    'moment':terms(values),'pairing_rank':r,'jacobian_dim_6':36,
                    'direct':q,'pairing_checks':intersections(f,t,classes)},'controls':tests}


def readable(obj,depth=0):
    # Keep short coefficient records on one line in the reference file.
    compact = json.dumps(obj,sort_keys=True,separators=(',',':'))
    if len(compact)<=94:
        return compact
    margin = '  '*depth
    if isinstance(obj,dict):
        parts = [json.dumps(k)+': '+readable(obj[k],depth+1) for k in sorted(obj)]
        left,right = '{','}'
    elif isinstance(obj,(list,tuple)):
        parts = [readable(item,depth+1) for item in obj]
        left,right = '[',']'
    else:
        return compact
    sep = '\n'+margin+'  '
    return left+sep+(','+sep).join(parts)+'\n'+margin+right


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--write',action='store_true',help='regenerate the reference JSON')
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(dir=ROOT) as work:
        receipt = replay(compile_cpp(work))
    # Normalize tuples and compare parsed records, independent of whitespace.
    raw = json.dumps(receipt,separators=(',',':'),sort_keys=True)
    if args.write:
        RECEIPT.parent.mkdir(exist_ok=True)
        RECEIPT.write_text(readable(receipt)+'\n')
        print('Wrote',RECEIPT.name)
    else:
        require(json.loads(RECEIPT.read_text()) == json.loads(raw),'receipt mismatch')
        print('PASS. The recomputed receipt matches.')


if __name__ == '__main__':
    main()

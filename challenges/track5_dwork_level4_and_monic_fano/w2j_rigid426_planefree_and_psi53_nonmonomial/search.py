"""Optional search replay. The verifier uses fixed witnesses and needs no search."""
import json
import os
import subprocess
import tempfile
from itertools import combinations, product
from pathlib import Path

from algebra import (P, branch, coords, det, equations, jacdet, moment,
                     mons, pack, planes, proj, require, rref, trace)
from geometry import geometric_certificate, smooth

ROOT = Path(__file__).resolve().parent


def choose_branch():
    roots = [i for i in range(P) if i**3 % P == 1]
    rows = sorted({proj([0 if i==j else t[i] for i in range(4)])
                   for j in range(4) for t in product(roots,repeat=4)})
    directions = [[proj([r[j]-w*r[i] for i,j,w in ll]) for ll in planes(4)]
                  for r in rows]
    count = 0
    choices = []
    for triple in combinations(range(1,len(rows)),3):
        indices = [0,*triple]
        distinct = [len(set(column)) for column in zip(*(directions[i] for i in indices))]
        if min(distinct)<3:
            continue
        count += 1
        a = [rows[i] for i in indices]
        try:
            smooth(a)
        except ValueError:
            continue
        choices.append((distinct.count(3),a))
    print('Rows, line filter survivors, smooth survivors',len(rows),count,len(choices))
    a = [list(row) for row in max(choices)[1]]
    geometric_certificate(a)
    print('Branch matrix',a)
    return a


def candidates(a):
    lift = [r+[0,0] for r in a] + [[0,0,0,0,1,0],[0,0,0,0,0,1]]
    for ll in planes(6):
        v = branch(a,ll)
        dirs = set(map(proj,v))
        pairs = [(i,j) for i,j in combinations(range(6),2) if proj(v[i])==proj(v[j])]
        if 6-len(pairs)!=len(dirs):
            continue
        if any(not det(list(q)) for q in combinations(dirs,3)) and (4,5) not in pairs:
            continue
        roots = [[r for r in range(1,P) if all((x-r*r*y)%P==0 for x,y in zip(v[i],v[j]))]
                 for i,j in pairs]
        for signs in product(*roots):
            sel = [[i,j,r] for (i,j),r in zip(pairs,signs)]
            c = [[(lift[i][k]-r*r*lift[j][k])%P for k,l,w in ll] for i,j,r in sel]
            for unit in mons(3,1):
                if len(rref(c+[unit],3)[1])>len(c):
                    c.append(list(unit))
            require(len(c)==3,'failed to complete basis')
            yield dict(pairs=ll,split=sel,change=c)


def run():
    a = choose_branch()
    u,t = coords(a),trace(a)
    pool = list(candidates(a))
    print('Candidate counts by number of linear equations',
          [sum(len(s['split'])==i for s in pool) for i in range(3)],flush=True)
    with tempfile.TemporaryDirectory(dir=ROOT) as work:
        exe = Path(work)/'thin'
        subprocess.run([os.getenv('CXX','c++'),'-std=c++20','-O3','-pthread',
                       str(ROOT/'thin.cpp'),'-o',str(exe)],check=True)
        with tempfile.TemporaryFile(mode='w+',dir=work) as stream:
            index = {pack(e):i for i,e in enumerate(mons(6,12))}
            print(len(pool),file=stream)
            for data in pool:
                v = moment(t,jacdet(equations(u,data)))
                print(len(v),' '.join(f'{index[k]} {x}' for k,x in v.items()),file=stream)
            deg6 = [pack(e) for e in mons(6,6)]
            for x in deg6:
                print(*(index[x+y] for y in deg6),file=stream)
            stream.seek(0)
            log = subprocess.check_output([str(exe)],stdin=stream,text=True)
            print(log,end='')
            size,*ids = map(int,log.splitlines()[-1].split())
            require(len(ids)==size,'bad selection')
            print(json.dumps([pool[i] for i in ids]))


if __name__=='__main__':
    run()

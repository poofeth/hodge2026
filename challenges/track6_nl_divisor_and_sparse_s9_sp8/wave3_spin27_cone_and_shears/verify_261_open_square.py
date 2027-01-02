#!/usr/bin/env python3
"""Residues, wedge squares and loss of order on the punctured chart."""
from itertools import product
from pathlib import Path
import json


def residues():
    counts=bad=0
    for d in range(1,6):
        for n in range(1,7):
            powers=(d,1,1)
            ann=[]
            for i in product(*(range(n*j)for j in powers)):
                if all(i[k]+powers[k]>=n*powers[k]for k in range(3)):
                    ann.append(tuple(i[k]-(n-1)*powers[k]for k in range(3)))
            assert ann==[(i,0,0)for i in range(d)]
            for i,_,_ in ann:
                # The residue square has numerator x^(2i) modulo x^d,y,z.
                bad+=int(2*i>=d)
                if d==1:assert 2*i<d
                counts+=1
    assert bad
    return dict(classes=counts,nonreduced_isotropic=bad)


def pairing():
    unit=[tuple(int(i==j)for j in range(3))for i in range(3)]
    xyz=(1,1,1)
    for k in range(3):
        denom=tuple(1-t for t in unit[k])
        assert tuple(unit[k][j]-1 for j in range(3))==tuple(-z for z in denom)
    # Columns d, e3, e1 have determinant g. Test at nonzero units as well.
    n=wrong=0
    for f,g,z in product(range(1,10),repeat=3):
        det=f*(0*0-0*1)-0+1*(g*1-z*0)
        assert det*f*g*z==f*g*g*z
        wrong+=(-det*f*g*z!=f*g*g*z)
        n+=1
    assert n==wrong
    return dict(units=n,orientation_faults=wrong)


def orders():
    faults=0
    for h in range(1,81):
        k=1
        while 2*k<h:k+=1
        assert k==(h+1)//2
        faults+=2*k>=h and k<h
    assert faults==79
    return faults


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(residues=residues(),pairing=pairing(),oversteps=orders())
    target=Path(__file__).resolve().parent/'receipts/261_open_square.json'
    target.parent.mkdir(exist_ok=True)
    target.write_text(json.dumps(out,indent=2)+'\n')
    print('261 passed',out)

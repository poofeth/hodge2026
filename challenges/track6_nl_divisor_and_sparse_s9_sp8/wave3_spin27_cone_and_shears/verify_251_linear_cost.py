#!/usr/bin/env python3
"""Restriction formulas, two growth variables, and the fourth-power test."""
from itertools import product
from math import comb
from pathlib import Path
import json


def restriction():
    tests=miss=0
    for M,z in product(range(81),range(-36,37)):
        R=25*M*M
        for i in range(2):R=5*R+4*abs(z)
        assert R==625*M*M+24*abs(z)
        miss+=R!=625*M*M+4*abs(z)
        tests+=1
    assert miss>0
    return dict(tests=tests,omitted_step_faults=miss,coefficients=[625,24])


def orders():
    tests=missing_n=missing_h=0
    for d,u,n,l in product((4,16),range(1,13),range(1,17),range(1,17)):
        # Normalize n/C1=n and log(h)/C2=l^d, slope plus one u.
        sufficient=n>=u and l**d>u**d
        if not sufficient:assert u>=min(n,l)
        missing_n+=n<u<l
        missing_h+=l<=u<n
        tests+=1
    assert missing_n and missing_h
    return dict(tests=tests,missing_n=missing_n,missing_h=missing_h)


def powers():
    rows=[]
    for r,d in ((2,4),(5,4),(17,16)):
        # Linear model n0=12r(1+M)+4. Integer division is exact here.
        seq=[]
        for M in range(d+3):
            n=12*r*(1+M)+4
            t=(n-4)//(3*r)
            m=r*t
            assert 3*m+4==n and 3*(m+1)+4>n
            seq.append(comb(3*m+40+d,d))
        for _ in range(d-1):
            seq=[b-a for a,b in zip(seq,seq[1:])]
        assert len(set(seq))>1
        diff=[b-a for a,b in zip(seq,seq[1:])]
        assert diff==[(12*r)**d]*3
        rows.append([r,d,diff[0]])
    return rows


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(restriction=restriction(),orders=orders(),powers=powers())
    path=Path(__file__).resolve().parent/'receipts/251_linear_cost.json'
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(out,indent=2)+'\n')
    print('251 passed',out)

#!/usr/bin/env python3
"""Generic arcs, trace and rank correction over the full base."""
from math import comb
from itertools import combinations_with_replacement
from pathlib import Path
import json

def arcs():
    out=[]
    for n in range(8):
        terms=list(combinations_with_replacement(range(7),n))
        generic={(len(t),tuple(i for i in t if i)) for t in terms}
        normal={(t.count(0),tuple(i for i in t if i)) for t in terms}
        assert len(terms)==len(generic)==len(normal)==comb(n+6,6)
        assert all(x+len(y)==n for x,y in normal)
        if n: assert len({(len(t),0) for t in terms})<len(terms)
        out.append([n,len(generic),len(normal)])
    # For a fixed rational direction (1,3,...) the linear relation
    # t_1-3t_0 vanishes, whereas on the generic arc it does not.
    relation={(1,):1,(0,):-3}
    def val(v):
        return sum(w*(v if j==(1,) else 1) for j,w in relation.items())
    assert val(3)==0 and val(2)!=0 and val(4)!=0
    return out

def trace():
    tests=faults=0
    # Basis 1,u,...,u^{d-1}, u^d=2. Multiplication by u^j.
    for d in range(1,24):
        for j in range(2*d+1):
            val=sum(2**((k+j)//d) for k in range(d) if (k+j)%d==k)
            assert val==(0 if j%d else d*2**(j//d))
            if j==0:
                for b in (1,13,2**34):
                    assert [5*val-5*d+5,val*b]==[5,d*b]
                    faults+=int(b!=val*b)
            tests+=1
    assert faults>0
    return dict(tests=tests,missing_trace_factor=faults)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(arcs=arcs(),trace=trace())
    f=Path(__file__).resolve().parent/'receipts/189_generic_return.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('189 passed',out)

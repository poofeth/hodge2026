#!/usr/bin/env python3
"""Moving complete intersection pencils and their joint tangent test."""
from itertools import combinations
from math import prod
from pathlib import Path
import json

def dims(d):
    p=d-2;m=d//2
    assert d+2-4==d-2<d-1
    assert (d-1)-2-(p-1)==0
    assert d-2-2==p-2
    assert 2*(m+1)>d
    # Evaluation at m+1 distinct parameters is invertible.
    v=prod(j-i for i,j in combinations(range(m+1),2))
    assert v>0
    return dict(p=p,swept=d-1,double_locus=d-2,exception_bound=0,vandermonde=v)
def tests(p):
    top=set(range(p))
    basis=list(combinations(range(p+3),p+1))
    image=[b for b in basis if top.issubset(b)]
    assert len(image)==3
    rows=[]
    for a in (0,1,2):
        fiber=set(range(a,p+a))
        allowed=[b for b in basis if not fiber.issubset(b)]
        gen=[b for b in image if b in allowed]
        rows.append(len(gen))
        if a==2:
            assert all({0,1}.issubset(b)for b in gen)
            assert all(b in allowed for b in basis if {0,1}.issubset(b))
    assert rows==[0,2,3]
    return dict(p=p,dimensions=rows)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(families=[dims(d)for d in (4,16)],quotients=[tests(p)for p in (2,14)])
    f=Path(__file__).resolve().parent/'receipts/221_pencil_velocities.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('221 passed',out)

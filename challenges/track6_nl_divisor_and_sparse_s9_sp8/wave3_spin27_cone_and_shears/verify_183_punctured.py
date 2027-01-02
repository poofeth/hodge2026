#!/usr/bin/env python3
"""Small tests of the reduction and extension computations."""
from itertools import product
from pathlib import Path
import json

def reduction():
    # Use lattices in the free module over a punctured DVR in x.
    # The j-th z layer is x^a[s-j] C[[x]], 0=a[1]<=...<=a[s].
    tests=lost=bad=0
    for a2,a3,a4,a5,a6 in product(range(3),repeat=5):
        a=[0,0]
        for v in (a2,a3,a4,a5,a6):a.append(a[-1]+v)
        for s in range(2,7):
            # coker of reduction, and kernel after quotient by z.
            coker=sum(i<a[s] for i in range(20))
            kernel=sum(a[s-j]<=i<a[s-j+1] for j in range(1,s) for i in range(20))
            # In this lattice model use the actual d controlling
            # each error B_a -> B_{a-1}.
            d=max(sum(a[k-j-1]<=i<a[k-j] for j in range(k-1) for i in range(20))
                  for k in range(2,7))
            assert coker<=d*(s-1) and kernel<=d
            assert kernel==coker==a[s]
            bad+=int(kernel!=0)
            lost=max(lost,d)
            tests+=1
    assert bad and lost==10
    return dict(tests=tests,nonflat_faults=bad,max_length=lost)

def top():
    # On the truncated polynomial ring in x,y the top Ext in
    # a length two presentation is the cokernel of [x^a,y^b].
    # Third and fourth variables can be included in the row
    # with corresponding pure powers to give finite length.
    samples=faults=sharp=0
    for powers in product(range(1,4),repeat=4):
        mons=list(product(*(range(v+2) for v in powers)))
        length=1
        for j in powers:length*=j
        p=sum(k-1 for k in powers)+1
        assert p<=length
        top_coker={w for w in mons if all(x<a for x,a in zip(w,powers))}
        assert len(top_coker)==length
        for k in (p-1,p,length):
            image_input={w for w in mons if sum(w)>=k}
            # Source cokernel uses the smaller submodule too.
            source={w for w in image_input if not any(x>=a and sum(w)-a>=k for x,a in zip(w,powers))}
            image=source&top_coker
            if k>=p:
                assert not image
                faults+=int(bool(source))
            else:
                assert len(image)==1
                sharp+=1
            samples+=1
    assert faults>0
    return dict(tests=samples,lower_power_faults=sharp,source_nonzero=faults)

def lifting():
    # 0 -> W -> E -> R_s -> 0 for R_s=k[z]/z^s and W=k.
    # The extension is specified by z^s applied to a generator.
    tests=nonflat=0
    for s in range(1,15):
        for a in range(-3,4):
            mat={(i+1,i):1 for i in range(s-1)}
            if a:mat[s,s-1]=a
            v=[1]+[0]*s
            for j in range(s):
                u=[0]*(s+1)
                for (k,l),x in mat.items():u[k]+=x*v[l]
                v=u
            assert v==[0]*s+[a]
            assert ((s+1)-len(mat)==1)==(a!=0)
            nonflat+=int(a==0)
            tests+=1
    return dict(tests=tests,missing_action_faults=nonflat)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(reduction=reduction(),top=top(),lifting=lifting())
    f=Path(__file__).resolve().parent/'receipts/183_punctured.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('183 passed',out)

# A full-order annihilator can lose almost all the information

The [shorter-jet test](HALF_JET.md) involves derived restriction. Simply asking that a fixed equation kill all cohomology sheaves **on the last jet** does not give a uniform homotopy exponent. There is an exact operation explaining the difference. It works even with just one smooth surface of support locally.

Put \(R_h=k[x]/x^h\). There is a complex \(T_h\) of free rank-one modules in consecutive degrees \(0,\ldots,2h-2\) with
\[
             [T_h]=1,\qquad H^{2i}(T_h)=k\ (0\le i<h),\qquad
                              H^{2i+1}(T_h)=0 .
\]
Its differentials are multiplication by the following successive powers of \(x\), written by exponent:
\[
                           1,h-1,2,h-2,\ldots,h-1,1 .
\]
Adjacent exponents sum to \(h\) or \(h+1\). At an interior term between exponents \(a,b\) the cohomology has length \(a+b-h\). The two ends have length one. The alternating free rank is one.

One can place the nonzero cohomology degrees at any prescribed sequence of even degrees beginning at zero by repeating each pair \((j,h-j)\) as many times as required. Consecutive pairs of the same type meet at a sum \(h\) and produce no extra cohomology. For any perfect complex \(E\) on the period jet, choose the gaps larger than the width of a bundle representative plus one. Then \(E\otimes T_h\) has **the same class**, also with supports, and every cohomology sheaf is a copy of a cohomology sheaf of \(E\otimes^{\mathbf L}_{R_h} k\) pushed from the center. Indeed use the truncation triangles of \(T_h\) and the flat bundle terms of \(E\) over the base. The shifted intervals of cohomology are disjoint and separated by gaps. This statement does not bound the thickness of the original central support.

## A local control at every order

On \(\operatorname{Spec} R_h[u,v]\) resolve the finite flat graph \(u=x,\ v=0\) by its two-equation Koszul complex \(E\). Tensor it with \(T_h\). The cohomology is killed by \(u\) and \(v\) at length \(h\). Yet on reduction to **any** length \(j\le h\), the least power of \(u\) homotopic to zero is \(j\). To see this, forget the two polynomial variables after restriction to the graph. The perfect direct image is \(T_h\otimes R_j\) and \(u\) acts as \(x\). The alternating trace of \(u^i\) on this free complex is \(x^i\). A nullhomotopic map has trace zero by cancellation, so \(i\ge j\). Conversely \(u^j\) acts by zero on the graph. This proof detects the failure even after completion along the graph.

For \(j\le\lceil h/2\rceil\), the middle term in degree \(2(j-1)\) survives as a free summand of the reduced complex since its incident exponents are \(h-j+1,j\) when both present. Its cohomology is killed by \(u^j\) and no smaller power. Thus the short-order criterion reads the actual large exponent in this example. The choice \(u-x\) would kill it throughout. The example distinguishes the two tests for a **specified equation**, without ruling out a better choice of equation.

[Check 273](receipts/273_last_layer.json) tests the cohomology before and after restriction, the exact class, the first nonzero obstruction to using the wrong exponent and the separated shifts.

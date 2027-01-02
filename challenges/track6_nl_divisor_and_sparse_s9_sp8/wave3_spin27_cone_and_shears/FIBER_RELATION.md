# A relation on one generic surface

Keep the jet, perfect complex with support, line \(L\), dimension \(d\) and codimension-two character of [the signed cost test](SIGNED_COST.md). There is a stronger sufficient condition with no bound on generic lengths. It tests one relation on a surface over a field of rational functions. The coefficients of the relation can have arbitrary degrees and denominators in those functions.

Use \(p=d-2\) general projection coordinates \(y_i=s_i/s_0\) as there. Take independent parameters for the projection as well as the generic plane point. Over their field, cut the projective surface
\[
                  W=V(s_i-y_i s_0:1\le i\le p)
\]
on the period jet. One can extend the field further. On the affine part \(s_0\ne0\) use the signed perfect trace \(s\) of this projection. Call a section \(r\) of \(L^b|_W,\ b\ge0\) a relation at length \(h\) if it is nonzero on the central surface and
\[
                    s(g\,r/s_0^b)=0\qquad\text{for all }g             \tag{1}
\]
on the affine part. It is enough to use polynomials in the affine coordinates of the embedding. The section can be multiplied by **any** affine function without leaving the trace kernel. Merely testing its trace alone would not have that consequence.

If there is such a relation, then
\[
             \boxed{\quad \log h>C(1+b)^d\quad\Longrightarrow\quad
                       \text{the ordinary class criterion}.\quad}      \tag{2}
\]
The constant is uniform in the complex, support, jet, field extension and rational functions. Equivalently, if there is no ordinary class, the first degree of a relation must be at least \((\log h/C)^{1/d}-1\) for every such signed presentation. The affine support can stay on a fixed set of surfaces throughout.

## Proof

For large \(m-b\) the restrictions
\[
    H^0(Y,L^m)\to H^0(W,L^m),\qquad
    H^0(Y,L^{m-b})\to H^0(W,L^{m-b})
\]
are surjective between free modules after extension to the generic field and the length \(h\) ring. This follows by the Koszul resolution, positive-twist vanishing and base change. One fixed lower bound for \(m-b\) suffices. The central surface is geometrically integral by Bertini and connectedness. Thus
\[
                    H^0(W,L^{m-b})\xrightarrow{\ r\ }H^0(W,L^m)
\]
is injective on reduction and its image is a free summand. The row matrix of [the projection proof](SIGNED_COST.md) at degree \(m\) factors first through restriction to \(W\), then through the quotient by this summand by (1). The free quotient has rank
\[
         q=h^0(W_0,L^m)-h^0(W_0,L^{m-b})
             =\delta b m-\tfrac12(\delta b^2+\kappa b),                 \tag{3}
\]
where \(\delta=\deg_L(Y_0)\) and \(\kappa=K_{W_0}\cdot L\). This is surface Riemann-Roch. The row module therefore has at most \(q\) generators, by the elementary divisor theorem over the principal Artin ring. The number of generators is unchanged by field extension, by flatness followed by reduction of the module modulo its own maximal-ideal multiple. Hence the original rows contain \(q\) or fewer generating rows over the original generic ring. In particular (1) itself need never be differentiated. It is the **row relations** over the field of all projection parameters that are differentiated.

Put \(n=3m+4,\ \lambda_k=\binom{k+p-1}p\). It suffices to have
\[
   h^0(Y_0,L^m)>q\left(\lambda_{n+1}+2p\lambda_n+
                       {p\choose2}\lambda_{n-1}\right),\qquad
                      \log h>C_0(m+1)^d.                              \tag{4}
\]
Indeed these are precisely the conditions of the projection proof with the new number of generators, **at full length**. The number on the right of the first inequality is \(O(bm^{d-1})\). The number on the left has positive leading term of degree \(d\). Choosing \(m\) a sufficiently large fixed integer multiple of \(1+b\) proves (2), also for \(b=0\).

The argument works as stated after shortening to a length \(h'\le h\) and using \(h'\) in (2). For instance a determinant identity giving zero minors of size \(q+1\) can be used at length \(\lfloor h/(q+1)\rfloor\) by [the Smith argument](SHORT_TRACE.md).

## What has to agree

This criterion uses the given action of functions on a complex obtained from the **same** global supported presentation as the projection varies. The trace of an individual multiplication operator is a local invariant with support. Equality of ordinary K-classes of two point presentations on \(W\) does not identify these traces. On a projective line in a plane, for example, two distinct affine points are rationally equivalent and the affine coordinate separates their traces. One cannot replace the projection by unrelated moving points with the same ordinary class, or prove (2) using the special value of the projection parameters only.

[Check 277](receipts/277_fiber_relation.json) tests the surface counts, an annihilator over a nonreduced base, and the failures of an ordinary point comparison and of a scalar trace check.

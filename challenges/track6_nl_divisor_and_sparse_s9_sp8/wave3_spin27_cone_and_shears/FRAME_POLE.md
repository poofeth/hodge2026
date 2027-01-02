# One determinant, including a nilpotent determinant on the box

Use the geometry and order conventions of [the one-equation
test](ONE_POLE.md). Let \(G\) be a rank \(r\) bundle on \(Z_n\)
with trivial determinant. Suppose its second character with
ambient forms on \(Z_{n-1}\) comes from \(z\in H^2(Y,\Omega_Y^2)\).
Use the usual half trace of the Atiyah square, as in the
[finite neighborhood test](FINITE_TUBE.md). The condition holds
if the K-class of the bundle is the restriction of an ambient
class with this character.

Suppose \(r\) sections of \(G(t)\), \(t>0\), have determinant
\(f\) **nonzero on the central thickness** \(Z_n\otimes_R k\)
for the residue field \(k\). Nonzero means as a section on
that scheme. It can be zero at every reduced point. If
\[
                            n\ge3rt+4 ,
\]
then [the one-equation conclusion](ONE_POLE.md) holds for
\[
                        z+\tfrac r2 t^2 c_1(L)^2 .
\]
Indeed \(m=rt\) and the determinant extends uniquely as a
section of \(L^m\) on \(Y\), by the ideal calculation (2) there
in form degree zero with \(n>m\). Its central extension is
nonzero. We prove that it supplies the required pole.

## The Cech calculation

Use trivializations on an affine cover. The transition matrix
\(g_{ij}\) carries frame coordinates from \(j\) to \(i\), so
\(g_{ij}g_{jk}=g_{ik}\). Let \(P_i\) be the local matrices of
the sections, with \(P_i=g_{ij}P_j\). Use frames compatible
with the given determinant. Differentials of functions on \(Z_n\)
are read in ambient forms on \(Z_{n-1}\).

For invertible matrices write
\[
 \begin{split}
      a(g)&=g^{-1}dg,\quad b(g)=dg\,g^{-1},\\
      U(g,h)&=\operatorname{tr}(a(g)\wedge b(h)),\qquad
      V(g)=\operatorname{tr}(a(g)^3)/3 .
 \end{split}
\]
Multiplication and graded cyclicity give
\[
 \begin{split}
 U(h,k)-U(gh,k)+U(g,hk)-U(g,h)&=0,\\
 dU(g,h)&=V(g)+V(h)-V(gh),\\
 dV(g)&=0 .
 \end{split}                                                         \tag{1}
\]
For the derivative use \(da=-a^2,\ db=b^2\). The two mixed
terms in the cube occur three times each, and the trace of a
fourth power of a one-form is zero by cyclicity.

In the total complex with differential
\(\delta+(-1)^{\text{Cech degree}}d\), take
\[
                   \tfrac12\left(U(g_{ij},g_{jk})-V(g_{ij})\right).
\]
It is a degree-four cocycle in \(A_n\) by (1). Its two-form
class is the half trace of the Atiyah square. In a common frame
the product of the two one-form transition derivatives has
trace \(\operatorname{tr}(g_{ij}^{-1}dg_{ij}\wedge
dg_{jk}g_{jk}^{-1})\). Trivial determinant before twisting
gives the stated polar correction. Thus the first condition
of (3) in the one-equation test holds.

For invertible \(P_i\), a primitive in the pole complex is
\[
             \tfrac12\left(U(g_{ij},P_j)+V(P_i)\right).               \tag{2}
\]
Indeed the Cech boundary of the first term is \(U(g_{ij},g_{jk})\).
Its derivative is \(V(P_j)-V(P_i)+V(g_{ij})\) and enters the
total differential with negative sign. This gives exactly the
cocycle after including the Cech boundary of the second term.

## No inverse on the neighborhood is needed

The first term of (2) has a simple pole in the determinant.
The second has at most a **double** pole. To verify this,
the numerator
\[
                \operatorname{tr}((\operatorname{adj}(P)dP)^3)
\]
is a polynomial three-form on matrix space divisible by
\(\det P\). On the determinant hypersurface the adjugate at
each point has rank at most one. For a rank-one matrix
\(u v^t\) the trace is then the cube of the scalar one-form
\(v^t dP\,u\), which vanishes for arbitrary matrix differentials.
This proves divisibility of every coefficient by the irreducible
determinant polynomial. In rank one the three-form is identically
zero.

Use the resulting polynomial numerators with the corresponding
powers of the determinant line. All identities for the primitive
in \(B_n\) are now polynomial identities in \(P_j,dP_j\) with
the transition matrices invertible. They hold identically
since they hold where the determinant is invertible on the
universal matrix space. This includes the derivative identities
with the numerator differential \(D_j\) in the one-equation
test. The change of local determinant frame is already included
by multiplying through by the appropriate power of the local
determinant. One may lift the local matrices to the ambient
space to calculate. The relation \(P_i=g_{ij}P_j\) and the
determinant relation hold to order \(n\), and differentiating
lowers the order by at most one. Thus all formulas descend to
the indicated terms \(Z_{n-1},Z_{n-2},Z_{n-3}\), even with
nilpotents in the period ring.

This proves the second condition of (3). The argument does
not treat inversion of a nilpotent as a permissible operation.
The polynomial identities are used **before** passing to the
thickening. No second frame or condition in codimension one
on the reduced surface is required.

[Check 247](receipts/247_frame_pole.json) tests the two Cech
identities, the derivative signs, the coefficient cancellation
at singular matrices, and an actual double pole. A test with
a nilpotent determinant distinguishes a nonzero section from
one nonzero on the reduced surface.

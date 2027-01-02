# Keeping the normal translations after deleting one quaternionic pair

We finish [the low-rank proof](LOW_RANK_HULLS.md) for a stable reflexive
rank-three sheaf \(R\) with \(c_1=0,\operatorname{ch}_2=a Z,\ a>0\)
on the marked Gaussian product. Its singularities are at most isolated
by that proof, so its fourth character is \(a^2 Z^2/12\).
The main issue in using [the triple argument](TRIPLES.md) on a subtorus
is that new degree-one classes there need not come from the full product.
We check the needed kernel on the smaller output space directly.

## The third character and simplicity on a translate

First \(\operatorname{ch}_3(R)=0\). For every sufficiently small rational
metric parameter \(v\) in [the metric proof](CENTRAL_ENERGY.md) the
singular bundle admits a hyperholomorphic connection off its singular
points, for the induced structure \(J_v\). Its rational quaternionic
subspaces are dense, since the matrix of \(J_v\) is rational in real
lattice coordinates up to one common scalar. One can approximate the
generators by rational ones before taking quaternionic spans. Restrict
to avoiding translates of the subtori of quaternionic dimension six.
The third character there is invariant under the right unit quaternions
by the invariant curvature formula. This holds also on the constant
cohomology representatives, since translation averaging commutes with
that pointwise action. By density it holds on every such subspace.
Any six real vectors lie in one of them, so it holds for the whole
constant six-form. In particular the lowerings for \(J_v\) kill the
third character. These are proportional to those for \(I-i g(v)\) in
the \(p,q\) notation, with \(I\) the identity matrix. Vary \(v\) and
use reality to obtain the eight lowerings and their upperings. There
are no degree-six invariants by [the Clifford calculation](RELATIONS.md).

Now use a translate \(W\) of the first seven quaternionic coordinates,
avoiding the singular points. The restriction for the original metric
is polystable by its hyperholomorphic connection. A proper parallel
splitting would have a line of first form \(x\) and a rank-two part.
Since \(c_3=0\), their classes give
\[
                          x(x^2-a Z|_W)=0 .                            \tag{1}
\]
The rank of the Hermitian matrix of \(x\) is even, by quaternionic
invariance. If it is at least six, multiplication by \(x\) on real
four-forms is injective by the symplectic Lefschetz identity. Split
off its kernel and use the identity on each number of kernel indices.
This would make \(aZ|_W\) one square, contradicting the rank-four
compression (2) of [the plane test](LOW_RANK_HULLS.md).

For positive rank at most four the kernel \(K\) is quaternionic of
dimension \(m\ge5\). The component of (1) with four indices on \(K\)
would force \(Z|_K=0\). But the symplectic bivector \(f_K\) of \(K\)
has squared norm \(m\) and pairs to \(m\) with the full \(f\) of
squared norm 8. The spectrum in [the trace formula](TRACE_BOUND.md)
therefore gives
\[
      f_K^\dagger T(Z)f_K\ge48m^2/8-8(m-m^2/8)>0 .
\]
Finally if \(x=0\), the rank-two part violates the seven-coordinate
version of (3) of the plane test. Thus the restriction has only scalar
parallel endomorphisms.

## The restricted obstruction kernel

Keep all sixteen input translations \(z_i\), as justified in the
[normal translation argument](LOW_RANK_HULLS.md). Only the fourteen
output coordinates \(q_0,\ldots,q_{13}\) remain. For \(A=I,g_0,\ldots,g_6\)
put
\[
             o_A=\sum_i (\pi_W A p_i) z_i,
\]
where the notation for a matrix acting from \(p\) to \(q\) is that of
[the trace proof](TRACE_BOUND.md). Projection drops the last two output
coordinates. The harmonic class \(o_A\) is primitive since it is traceless
and contraction lands in the scalar endomorphisms. Each
\(\operatorname{tr}(o_A z_j)\) is zero by restricting the corresponding
component of \(N_A(aZ)=0\). Since the quaternionic adjoint of \(o_A\) is
again a sum of a scalar times a translation, its norm is zero by the
primitive degree-two identity. Thus \(o_A=0\) in the Ext algebra on \(W\).

For any degree-one class \(u\) there define \(\sigma_2(u)\) using all
sixteen translations and the fourteen outputs. It is killed by the
eight projected lowerings. This follows by inserting \(o_A\) next to
\(u\) in the trace formula. Only the translations have to anticommute
with one another for this insertion.

For the color weights of [the triple test](TRIPLES.md) there is **no**
weight \(-3\) in this joint kernel. Here is the exact linear test.
Index the columns by ordered exterior bases \(p_I q_J\) with two input
indices in \(\{0,\ldots,15\}\), three output indices in
\(\{0,\ldots,13\}\), and four odd indices in total. There are
\[
         \binom82\,7\binom72+8^2\binom73=6356
\]
columns. For each matrix and each member \(i\in I\) insert its signed
output in \(J\), omitting repetitions or out-of-range entries. The
sign includes the number of remaining inputs to its right and the
number of outputs crossed on insertion. Stack the eight maps with
one input and four outputs on the target. [Check 209](receipts/209_missing_pair.json)
finds **6,356 pivots** modulo 101. This proves injectivity in characteristic
zero. For \(\sigma_0(u)\) the assertion is automatic.

## The surviving triples

Use \(X,Y\) of [the original triple test](TRIPLES.md), retaining the
terms involving the normal translation \(z_{15}\). The only scalar
indices needed explicitly are \(0,2,4\). For every choice of positive
metric weights on the seven pairs, the traces of \(Xu,Yu\) paired
with the remaining power of the symplectic form vanish for all \(u\).
For \(X\) this follows from the color count on one output. For \(Y\)
it would require the component of weight \(-3\) just excluded.
By nondegeneracy of the degree-one pairing this proves primitivity,
as in the original argument. Changing the pair weights does not
affect hyperholomorphicity or the fixed quaternionic adjoint.

Let the inverse metric weights on the last four remaining pairs tend
to zero. The limiting trace uses the first three pairs only, so the
Gram matrix is the same as in the full product:
\[
                   \begin{pmatrix}3&48a\\48a&4032h a^2/3\end{pmatrix},
              \qquad h=3/6 .
\]
Its determinant is \(-288a^2\), impossible for a limit of nonnegative
forms. This proves the stable rank-three case and completes the theorem.

[Check 209](verify_209_missing_pair.py) also recomputes the matrix from
the exterior products, tests the kernel after a lost input and checks
the lower bound on \(K\). The rank computation concerns the displayed
bidegree and color only.

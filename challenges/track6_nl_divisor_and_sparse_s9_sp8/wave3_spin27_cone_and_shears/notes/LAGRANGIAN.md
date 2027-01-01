# The symplectic plane escape

Two different checks give different answers. The linear trace equations in the real four-dimensional lattice admit positive multiplicities already at Gram determinant four. At the level of saturated pairs and triangles there is **no closed family at any determinant**. Here a closed family would have a matching neighbor at every nonzero corner. This test concerns the plane and matching rules in Wave 2 [lagrangian.py](../../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md) and [lag_pair.py](../../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md).

## The equations tested

Use \(\mathbb Z^4\) and tensor words \(J_0=JI,\ C_1=XI,\ C_2=ZX,\ C_3=ZZ\). Put \(t(v,w)=(v^t C_jw)_j\) and \(t(v)=t(v,v)\). A vertex is a primitive rank-two \(J_0\)-Lagrangian lattice. At a shared primitive ray \(v\), write the neighboring lattices in bases \((v,w),(v,z)\). The edge condition is \(|w^tJ_0z|=1\). In arbitrary plane bases this is the rank-one condition with gcd one on the cross symplectic pairing matrix. Indeed its two kernels are the common line and its remaining entry in adapted bases is the stated integer.

In a plane with integral basis, denote by \(\ell_v\) the covector \(\det(v,-)\). Its square is sign-independent. For the linear test assign a vector \(h_e\) to each oriented edge, reversing sign on reversal. At each vertex the signed sum of the \(h_e\otimes\ell_v^2\) must be the triple of restricted binary forms \(C_j\) times the positive multiplicity. This allows more than one neighbor at one ray.

For the saturated matching test a scalar support is a basis pair satisfying \(t(v,w)=0\), or a primitive triangle \(v,w,w-v\) up to signs, with \((v,w)\) a lattice basis. This is exactly the list of cliques of pairwise determinant one with at least two rays. In basis coordinates a third ray must be \((1,\pm1)\) up to sign, and those two choices cannot both occur. There is no single-ray solution since evaluating on its own ray gives \(t(v)\ne0\). The nonzero coefficient at \(v\) is \(t(w)\) on a pair and \(t(w,w-v)\) on a triangle. These formulas follow by expanding the two or three binary squares. Matching through \(v\) requires the coefficient on the other side to be its negative. This is stronger than matching sums of several decompositions.

## All-height obstruction

Define \(I_0=C_1 C_2 C_3=-XJ\) and \(K_0=J_0 I_0\). The three skew units are signed permutations. Write \(p=v^tv\). The mutually orthogonal vectors \(v,I_0v,J_0v,K_0v\) have squared length \(p\). Since \(w\) is symplectically orthogonal to \(v\), write
\[
 w=(a v+b I_0v+c K_0v)/p,\qquad
 z=(A v+B I_0v+C K_0v)/p
\]
with the six coefficients given by integer dot products. Then \(|bC-cB|=p\). In the orthonormal target frame
\[
 \big(t(v),t(v,K_0v),t(I_0v,K_0v)\big)/p
\]
the vector \(t(w)\) has coordinates
\[
                 (a^2+b^2-c^2,\ 2ac,\ 2bc)/p .
\]
Indeed \(I_0\) commutes with the three symmetric letters and \(K_0\) anticommutes with them. Direct expansion gives \(t(v,I_0v)=0\) and the three frame numerators have squared norm \(p^2\) and zero mutual dot products. This also gives \(t(v,w)=(a,c,0)\) in this frame.

A pair therefore requires \(a=c=0,\ w=\pm I_0 v\) by primitivity. Two pairs cannot have opposite coefficients. For a pair against a triangle the edge condition gives \(|C|=1\). The two transverse coordinates give \(B=0,\ A=p/2\), and the first coordinate would require \(3p^2=4\), impossible.

For two triangles the last two coordinates of the matching condition give
\[
                 bc+BC=0,\qquad (2a-p)c+(2A-p)C=0.
\]
Write
\[
 (c,C)=d(r,s),\quad (b,B)=\pm e(-s,r),\quad
 (2a-p,2A-p)=f(-s,r),\quad \gcd(r,s)=1 ,
\]
where \(d,e>0\) and \(f\) is integral. The edge gives \(p=deL\) with \(L=r^2+s^2\). The first coordinate of the matching equation gives
\[
             f^2+4e^2=4d^2+2d^2e^2 L .
\]
The expansions of \(w,z\) also give \(r w+s z=(r+s)v/2+K_0 v/e\). Since \(K_0 v\) is primitive, \(e\) divides 2. If \(e=1\), then \(r+s\) is even, so \(r,s\) are both odd. In this case \(p\) is even and \(b\) is odd. If \(e=2\), then \(r+s\) is odd by primitivity of \(K_0v\). Now \(L\) is odd and \(f^2/4+4=d^2(1+2L)\) forces \(d\) even by reduction modulo four. Hence every successfully matched corner has \(p\) even, and one with \(p=2\bmod 4\) must have \(b\) odd.

Suppose all three corners of a triangle match. The three rays \(v,w,w-v\) have even norm squared. Their reductions modulo two are the three nonzero vectors of a two-dimensional Lagrangian plane, since the lattice basis is saturated. The even-weight hyperplane is the symplectic orthogonal of the all-ones vector, as \(J_0\) permutes entries modulo two. The plane is its own symplectic orthogonal, so it contains the all-ones vector. The other two nonzero vectors have weight two. The alternating pairing \((I_0v)\cdot w\) vanishes on the whole plane modulo two because it vanishes on the all-ones vector paired with any even vector. At either weight-two corner this contradicts the required odd \(b\). This proves the claim without a search radius.

## Finite checks and the larger model

The [exact census](../receipts/05_lagrangian.json) enumerates primitive Plücker vectors \((a,b,c,d,-b,e)\) with \(ae+b^2+cd=0\) through squared norm 36. These are precisely the isotropic decomposable vectors in the chosen order. A Gauss-reduced basis has first squared length \(k\) with \(3k^2\le4D\) at Gram determinant \(D\). This follows from the second length being at least \(k\) and the inner product having magnitude at most \(k/2\). The reader reconstructs each oriented basis and checks its exterior product. It finds 636 planes, 4,840 edges and 2,802 pair or triangle supports. Just 16 undirected corner matches survive. Eight have determinants \(2,2\) and shared squared length 2. Eight have determinants \(26,26\) and shared squared length 10. No support even has two matched corners in this range.

The same calculation solves the linear equations at determinant at most four over the rationals. Of 20 planes, successive span pruning leaves 12 and then 10. Their 16 edges admit the positive multiplicities in the receipt, of sum 30. Altering a single entry of an edge vector violates a return equation. Thus a failure of the linear test would be an incorrect explanation of the obstruction.

There is a separate restriction for a full sixteenfold attempt in the symmetric chart. A projectively flat list of slopes \(H\otimes S\) with \(S\) real symmetric must span all 36 spatial symmetric directions if its centered character is \(aZ\ne0\). Indeed the mixed minor with one row and column from each of the two opposite blocks recovers the entire covariance tensor \(E[S_{ij}S_{kl}]\). The covariance for \(Z\) has positive weight on every symmetric Pauli axis, with weights 3 on the identity and the five active \(C_j\), 1 on the other 30, up to scale. This follows by adding the second minors as in [the Wave 2 symmetric chart](../../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md). In particular balanced reflections \(S=2P_U-I\) in half-dimensional real Lagrangian subspaces are all traceless and cannot suffice, with or without the saturated matching hypothesis. If a common orthogonal symplectic unit defines these subspaces, the reflections also anticommute with that unit. Independent positive tensor averages cannot remedy the deficiency by the equality part of the trace bound. This span test does not cover arbitrary slope transforms, arbitrary multiplicity relations in the uncentered four-dimensional plane problem, or general complex Lagrangians.

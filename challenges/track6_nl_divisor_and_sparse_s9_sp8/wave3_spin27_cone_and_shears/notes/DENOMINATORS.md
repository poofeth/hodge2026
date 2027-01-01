# Every real denominator can be made regular

Consider the exterior character of any finite product of the rank-448 sites. Allow an arbitrary real symplectic change of the graph coordinates, followed by restriction. No complex structure on the matrix of couplings is required. Then the total mass is positive. Independent rotations of the sites, arbitrarily close to the identity, can make **every** denominator invertible without changing a single output coefficient.

This extends the denominator part of [the skew result](REGULAR.md). Rank of the response at an individual site needs its own argument.

## Two independent groups of rotations

In one site's real symplectic space of dimension eight put \(J_0=JII\) and \(H=IIJ\). The three skew operators \(J\otimes c\) for \(c=XI,ZI,JJ\) commute with \(J_0,H\), square to \(-I\) and anticommute in pairs. They and their three pair products preserve the Gram matrix of Plucker coordinates by [the six integer tests](receipts/65_regular.json). The multilinearity argument of [the skew result](REGULAR.md) shows that the entire exterior character is unchanged.

Complexify and use the \(+i\) eigenspace \(X\) of \(J_0\), with the \(-i\) space identified with \(X^*\) by the symplectic pairing. Split \(X\) into the two two-dimensional spaces \(X_1,X_2\) for \(H\) with eigenvalues \(i,-i\). On each, the generators act as \(ic\) with \(c=X,Z,\pm iJ\) respectively. These generate the usual action of \(SU(2)\). The two actions are independent. The triple product of the generators is up to sign \(J_0 H\) and the pair products therefore give the same three actions with a relative sign between the two spaces.

For each of the 48 original labels, the complex span of the rotated wedges contains the top wedge of the \(+i\) space of \(J\otimes A/\sqrt{50}\), with \(A=3XI+4ZI-5JJ\). This is the frequency-four projection of [the previous calculation](REGULAR.md). In \(X\) this space selects a line in each \(X_j\), since \(A\) is traceless there and squares to \(50 I\). In \(X^*\) it selects their annihilator since the plane is Lagrangian. Acting by the independent groups gives all the planes
\[
                   F\oplus F^\circ,\qquad F=f_1\oplus f_2,
                   \qquad f_j\text{ any complex line in }X_j .
\]
Here \(F^\circ\) is the annihilator of \(F\) in the dual. For the product, use all \(s=2m\) such two-dimensional spaces independently.

## A compression lemma for symmetric forms

Let \(R:X\to X^*\) be an invertible complex symmetric form on a sum of \(s\) two-dimensional spaces. Its restriction to a generic \(F=\bigoplus f_j\) as above is nonsingular.

Indeed write \(B\) for the matrix of the \(s\) separate column vectors spanning the lines. Suppose the maximum rank of \(B^t R B\) were deficient. On its constant-rank open set, take any nonzero kernel vector \(u\). Differentiating the form on this vector gives zero in every direction. One can extend the vector locally in the kernel by solving on a fixed nonzero minor, and both terms from its derivative then vanish. With \(p=Bu\) this gives
\[
                         u_j(Rp)_j=0\qquad(1\le j\le s)
\]
by varying the \(j\)-th column. Thus the supports \(A,B_0\) of \(p,Rp\) are disjoint and nonempty.

For any fixed such supports, the possibilities for the projective vector \(p\) have dimension at most \(\min(2|A|,2|B_0|)-1\) by invertibility. On \(A\) the lines are determined by \(p\). On \(B_0\) they are determined by the annihilators of the nonzero rows of \(Rp\). At most \(s-|A|-|B_0|\) lines remain free. The sum of these dimensions is at most \(s-1\). Finitely many such families cannot contain an open set of the \(s\)-dimensional space of choices. This proves the lemma.

[Verifier 65](verify_65_regular.py) checks all 764 symmetric permutation matrices in dimension eight. It also tests two failure mechanisms. An entire mode can be in the radical of a singular form. An alternating nonsingular input gives singular compressions with an odd number of modes.

## Application to a real Lagrangian

The kernel \(L\) of the first graph row is real Lagrangian. Its complexification is the graph of an invertible symmetric map \(R:X\to X^*\) in the above splitting. Indeed a nonzero vector of \(L_{\mathbb C}\) cannot lie in either eigenspace. The symplectic pairing of the vector with its conjugate would be nonzero by definiteness of the compatible complex structure, contradicting reality and isotropy. Symmetry follows from the graph being Lagrangian.

The complex plane \(F\oplus F^\circ\) is transverse to \(L_{\mathbb C}\) exactly when \(R\) restricts nonsingularly to \(F\). The lemma supplies such a plane. The determinant is linear in each site's wedge. Thus it cannot vanish on the entire real rotation orbit of any tuple. The nonzero sets are open dense by connectedness and real analyticity. Intersect them over the finite list of tuples. On this intersection the mass is a positive sum with strictly positive squared determinants. The preservation of the Gram tensor proves positivity also for the original parameters.

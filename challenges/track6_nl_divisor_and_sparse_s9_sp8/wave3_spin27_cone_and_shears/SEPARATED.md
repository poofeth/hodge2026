# Rank 17 without auxiliary commutator conditions

One can retain the exact second character in [the one-bundle construction](ONE_BUNDLE.md) while keeping its auxiliary choices freely liftable. Repeated trivial source summands can themselves have obstructed deformations, as in [the source calculation](SOURCE.md). We use distinct flat lines and two separated polar powers instead. A rank-32 intermediate bundle suffices in place of the rank 272 used for the short formula.

Fix one joined scheme in [the tower](TOWER.md) and a representative
\[
          y=[D_+]-[D_-],\qquad \operatorname{ch}(y_0)=bZ,
                          \qquad \det D_+\simeq\det D_- .
\]
The resulting rank-17 bundle \(D\) has trivial determinant, second character \(bZ\) and a lift over this whole joined scheme. For the fixed central objects the following three problems over the specified periods have **the same formal smoothness test**.

1. Deform \(D_+,D_-\) on the same abelian family, allowing determinants to vary.
2. Deform the new rank-17 bundle \(D\).
3. Deform the new four by four determinant equisingularly with the specified divisor line.

Existence over any particular Artin period base, and existence of a compatible formal section, are also equivalent for the three problems. A failure at some other jet of one problem need not occur at every jet of another. The proof uses liftable correspondences of deformation problems. It does not assert that any of these spaces is smooth.

## Three lifting rules

All arguments below concern the marked central objects. Use \(H\) relatively very ample on the sixteenfold, \(\lambda=c_1(H_0)\), and write \((k)\) for twisting by \(H^k\).

* A sum of distinct flat lines deforms by its separate lines. Cross first Ext vanishes. A sufficiently separated list of twists of fixed bundles also deforms by its separate bundles, since the cross first Ext in each order vanishes by Serre vanishing and duality. To retain a splitting across a small extension, make the given lower transition matrices block diagonal. The new off-diagonal errors are one-cocycles and can be removed. Flat lines lift over moving periods by the smooth dual family. We take auxiliary sums of product one initially, using distinct torsion lines, and allow those products to move in subsequent deformations.
* If \(0\to N\to G\to C\to0\) is a central exact sequence and \(\operatorname{Ext}^1(N,C)=0\), then a lift of \(G\) admits a lift of the subbundle, with its existing lift on the smaller base prescribed. The local obstruction is the lower off-diagonal overlap class as in [the persistence argument](PERSISTENCE.md). Conversely given lifts of \(N,C\), the extension between them lifts if \(\operatorname{Ext}^2(C,N)=0\), by the upper triangular overlap calculation. These two vanishings together suffice for comparing the problems, even if \(\operatorname{Hom}(N,C)\ne0\).
* For \(0\to T\to B\to U\to0\) with \(B\) a sufficiently high positive twist and \(T\) a fixed sum of flat lines, the quotient \(U\) recovers the sequence in deformations. The obstruction and ambiguity groups are those of \(\mathcal Hom(B,T)\) in degrees two and one, both zero. This is the [fixed quotient argument](ONE_BUNDLE.md). Alternatively for \(0\to K\to T\to B\to0\), keeping \(K\) fixed gives the same Hom sheaf for the defects of the local lifts. An infinitesimal endomorphism of the middle term fixing \(K\) vanishes on \(K\), so factors through \(B\) with values in \(T\). The same vanishings apply. In either orientation, given lifts of the original high bundle and the flat lines, the map between them lifts by \(H^1(T^\vee\otimes B)=0\).

Here is why comparing problems by these rules is legitimate. Insert the extra data, such as a subbundle, as a third deformation problem with maps to both sides. Suppose each map has the small-extension lifting property, preserving any specified smaller choice. Then every deformation on either side can be reached by the extra data, by taking successive small extensions from the center. If the first side is formally smooth, first reach any smaller deformation on the second side. Lift its image on the first side, lift the extra data and forget to the second side. This proves formal smoothness there. Interchanging the roles gives the converse. The same reasoning transports compatible formal sections one order at a time. This uses no choice of a canonical filtration.

## Reducing the starting pair

Pad the two initial bundles by identical, widely separated polar lines, taking enough to reach a common rank \(s\ge17\). Use at least two added lines, with total tensor product the inverse common determinant. For instance take different positive high powers of \(H\) and a final compensating negative power times that inverse. The ordinary lines lift freely, and the inverse line can be lifted by the determinant of the appropriate bundle. Its lift can be adjusted from a smaller lift by a line trivial on the central fiber, using the dual abelian scheme. Thus the padded bundles have trivial determinant initially. These operations do not impose an equality of the two deformed determinants.

Twist both by the same high multiple \(16w\). From each take the quotient by \(s-16\) distinct flat lines of product one, then untwist by \(sw\). Call the results \(A,B\). The quotients exist by generation and the rank-failure codimension seventeen. Every choice of a general map at the center can be made over the joined scheme by the high twist and base change. Both results have rank 16 and trivial determinant. Since all ranks and first characters in the two operations agree,
\[
                        \operatorname{ch}_2(A)-\operatorname{ch}_2(B)=bZ .
\]
The lifting rules compare this pair with the initial pair. In particular the method uses no repeated copies of a given unknown bundle in a Koszul polynomial.

## A rank-32 intermediate step

Fix \(a\) sufficiently large after \(A,B\). Use a sum \(T\) of 32 distinct flat lines and put
\[
        0\to K\to T\to B(17a)\to0,\qquad
                 C=A(15a),\qquad G=K\oplus C .
\]
The middle map is a general surjection. The third lifting rule applies to \(K\). To apply the second to \(G\) we have
\[
                    \operatorname{Ext}^1(K,C)=0,\qquad
                    \operatorname{Ext}^2(C,K)=0 .
\]
For the first group the outside terms are \(\operatorname{Ext}^1(T,C)\) and \(\operatorname{Ext}^2(B(17a),C)\), with a positive twist \(15a\) and a negative twist \(-2a\). For the second they are \(\operatorname{Ext}^1(C,B(17a))\) and \(\operatorname{Ext}^2(C,T)\), with twists \(2a,-15a\). This explains the strict separation of the powers. In particular possible nonsplit deformations in the other orientation cause no lifting requirement.

The Chern calculation gives
\[
              \det G=H^{-32a},\qquad
              \operatorname{ch}_2(G)=bZ-512a^2\lambda^2 .
\]
After \(a\) is fixed, let \(n\) be sufficiently large. Use 16 distinct flat lines of product one as the subbundle of \(G(n)\) and denote the rank-16 quotient by \(R\). It again recovers the preceding data in the sense of the lifting rules. Write \(Q=R(-2(n-a))\). Then
\[
          \det Q=\mathcal O,\qquad
          \operatorname{ch}_2(Q)
                  = bZ-16\big((n-a)^2+33a^2\big)\lambda^2 .            \tag{1}
\]

## Exact cancellation at fixed final rank

Take positive integer pairs \(z,x\) starting at \((1,1)\) and iterate
\[
            (z,x)\longmapsto (35z+204x,\ 6z+35x).
\]
The identity \(35^2-34\cdot6^2=1\) shows \(z^2-34x^2=-33\) at every step. Set \(n=(z+1)a,\ p=2xa\), choosing a sufficiently late pair for the preceding construction. In particular \(n\) is unbounded for fixed \(a\), so no effective Serre threshold is presumed. Form
\[
                            D=Q(-p)\oplus H^{16p} .
\]
Its determinant is trivial. The added polar term in the second character is \(136p^2\lambda^2\), exactly canceling the negative term in (1).

The last summand \(L=H^{16p}\) is a positive line. Let \(J=Q(-p)\) and \(k=2(n-a)+17p\). We have
\[
              \operatorname{Ext}^1(L,J)=H^1(R(-k))=0,\qquad
              \operatorname{Ext}^2(J,L)=H^2(R^\vee(k))=0 .
\]
Apply the quotient sequence and its dual, using \(k,k-n\) both tending to infinity. The first calculation has negative twists in degrees one and two, the second has positive twists in those degrees. Thus the second lifting rule applies with subbundle \(L\). This gives the claimed comparison to the one-bundle problem, and [the fourfold reduction](ONE_BUNDLE.md) gives the comparison to the determinant.

The line summand rules out stability for this rank-17 presentation. The result separates the initial bundle obstructions from new obstructions caused by repeated auxiliary summands. In particular the revised source calculation cannot decide smoothness for an arbitrary preimage of the joined K-theory class. There is no estimate on the final polar degree independent of the initial bundles.

[Check 117](receipts/117_separated.json) verifies the rank, Chern arithmetic and degree signs on 162 choices including six successive integer pairs. It rejects 486 twist errors and a change of one recurrence coefficient.

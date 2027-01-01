# Shifted reflections and the number of distinct angles

Consider any nonzero equality case in the real symmetric chart with projectively flat vertices of slopes proportional to
\[
                H\otimes S_U,\qquad S_U=2P_U-I-M ,
\]
where \(M\) is common to the whole list. The subspaces may have different dimensions. Matrix loops and multiple labels are allowed. In each unit active direction \(C=\sum a_j C_j\) form the real eigenvalues of the compressions \(C|_U\), over **all** subspaces on the list. Then

* At least **eight distinct values strictly between \(-1\) and \(1\)** must occur.
* If one of the line vertices lies in an eigenspace of \(C\), at least **nine** interior values must occur.

These lower bounds hold separately for every active direction. They concern the original matrices, before averaging or a change of frame. A spectral value is the cosine of twice a principal angle with the positive four-space. We also show that the [nine masses](LAYER_MASSES.md) and [3,708-subspace bound](REFLECTIONS.md) apply after an explicit change of frame and weights.

## What the shift can be

Use the [independent parameter test](DIRECTIONS.md) and the traced equations of the [layer proof](LAYER_MASSES.md). Write \(p_U>0\) for the ranks including all multiplicities and all vertices at the same slope. The mean of \(2P_U-I\) is \(M\), by centering. All returns at one vertex are supported separately in \(U\) or \(U^\perp\). The loops disappear on taking trace. Therefore \(\{M,C_j\}\) commutes with each \(P_U\). The covariance of the centered slopes is a positive multiple of the diagonal matrix of variances \(3,1\) in the [minor calculation](MINORS.md), since the opposite blocks of each slope recover every product of two entries. In particular the centered slopes span all real symmetric matrices. A matrix commuting with all their differences is scalar, since the mean is zero. Hence \(\{M,C_j\}=2m_j I\).

The only such symmetric \(M\) are \(M=\sum m_j C_j\). Indeed subtract this combination. The remainder anticommutes with all five, whose ordered product is \(I\) up to sign. The [matrix check](../receipts/22_shift.json) also computes rank 31 for these conditions on the 36 symmetric words. Put \(c=1-|m|^2\). We have \(\mathbb E S_U^2=I-M^2=c I\), so \(c>0\). In particular no centered matrix is zero.

In the common normalization the traced equations are
\[
 \begin{split}
  \sum_{e:\ V\subset U} (t_e)_j R_e &=p_U P_U(C_j-m_jI)P_U,\\
  \sum_{e:\ U\subset W} (t_e)_j R_e &=p_U (I-P_U)(C_j+m_jI)(I-P_U).
 \end{split}                                                        \tag{1}
\]
Inclusions in these sums have codimension one. Here \(R_e\) is the projector on the real difference line. Each edge has the same five coefficients in the two sums at its ends. For every unit vector \(v\) put \(x_v=(v^t C_j v)_j\). Its norm is one. Thus \(x_v\pm m\ne0\), so every nonzero subspace needs at least one lower neighbor. By the same argument every proper subspace needs at least one upper neighbor. This gives both endpoints and all levels.

## Strict interlacing forces more angles

Fix the direction \(C\). On \(U\), each term from a lower neighbor is a multiple of \(vv^t\), where \(v\) is its unit normal inside \(U\). Each spectral block of \(C|_U\) must meet the support of some such normal by the diagonal part of (1). Any two **different** blocks must meet the support of a common normal. Indeed take orthogonal unit eigenvectors \(b,d\) from the two. Then \(x_b\cdot a\ne x_d\cdot a\), so
\[
                 \sum_j (b^t C_j d)^2=(1-x_b\cdot x_d)/2>0
\]
by the [polarization check](../receipts/20_walls.json). The scalar shift has no mixed entry. The first part of (1) now requires a normal with both projections nonzero.

Suppose the normal has components in exactly the blocks of eigenvalues \(y_1<\dots<y_h\), with squared lengths \(q_i>0\). The compression to the lower neighbor keeps every old eigenvalue with its multiplicity, except for **one deletion from each selected block**. In place of the deleted values it has one new value strictly in each of the \(h-1\) intervening open intervals. In fact, split off the old eigenvectors perpendicular to all the chosen components. In the remaining space the characteristic polynomial on the perpendicular hyperplane is the cofactor
\[
                    \sum_i q_i\prod_{j\ne i}(z-y_j).
\]
Its signs at the selected points alternate. A new point may coincide with an unselected old value. The same rule holds on \(U^\perp\) using the upper neighbors, by the second part of (1).

The simplest consequence already excludes partial matchings. Relative to the two four-spaces of \(C\), take mutually orthogonal paired unit directions, one in each half. On each pair let the raw reflection exchange the two up to a common sign. On the remaining two complements allow arbitrary orthogonal reflections separately. The compression on the positive space of this raw reflection has only \(0,1,-1\) as possible eigenvalues. In a partly matched corner the matched block and an unmatched block coexist on one of \(U,U^\perp\). Their mixed entry would require an interior value between 0 and an endpoint. No such neighbor exists. In particular allowing different orthonormal bases, rotations, signs and unused dimensions from corner to corner cannot fix this model. The full argument below also excludes lists using just the two extreme types of corner.

### The finite check in ordered positions

If the interior list has \(n-1\) values in increasing order, use indices \(1,\ldots,n-1\) and reserve \(0,n\) for the endpoints. A profile is a multiset \(s\) of \(k\) indices with \(0\le k\le8\). Keep exactly the initial profiles satisfying
\[
                        k-s(0)\le4,\qquad k-s(n)\le4,
\]
where \(s(i)\) is the multiplicity. The complementary compression has the negatives of all interior eigenvalues with equal multiplicities. Indeed the off-diagonal block of \(C\) takes an eigenvector of eigenvalue \(x\) to one of eigenvalue \(-x\) with squared norm multiplied by \(1-x^2\), since \(C^2=I\). The endpoint counts on the complement are \(4-k+s(0)\) at the negative end and \(4-k+s(n)\) at the positive end. Use the ordered list of **negated, reversed** interior values for the complementary side, so the index map there is \(i\mapsto n-i\). The original numerical list need not be symmetric.

Take the union of original profiles and their complements in these two index conventions. It is closed under the complement rule. For every profile and each unordered pair of its distinct blocks, including a block paired with itself, enumerate the possible deletions whose support contains that pair. Enumerate all ways of inserting one index strictly between successive selected indices. If there is no resulting profile left for any one required pair, remove the profile and its complement. Repeat to a fixed point. No member of a true union can be deleted, by (1) and the cofactor rule. Accidental extra possibilities from taking the union only weaken the check.

[Verifier 21](../verify_21_angles.py) enumerates the ordered positions, without choosing a spacing. The [receipt](../receipts/21_angles.json) gives all rounds.

| Interior values | Profiles left | Possible line indices |
|---:|---:|---|
| 0 to 6 | 0 | none |
| 7 | 31 | 4 |
| 8 | 80 | 4, 5 |
| 9 | 190 | 0, 4, 5, 6, 10 |

For seven interior values the counts, starting with the unrestricted profiles, are \(935,359,127,65,51,33,31\). If every line has the same eigenvalue \(t\), the bottom equation along \(a\), using the line equation on the other end of each edge, reads
\[
        (t-m\cdot a)\sum_{\dim V=1}p_V P_V
                    =p_0(C+(m\cdot a)I).
\]
The left side is semidefinite and the right side indefinite. This excludes seven. The next row excludes eight when an endpoint line is present. A surviving row does not assert existence.

## Removing the shift in the traced equations

Let \(T=(I-M)^{1/2}\) be the positive square root. For \(U'=TU\) put
\[
          g_U=\det((T^2)|_U),\qquad
          r_U=g_U^2/c^{\dim U},\qquad p'_{U'}=r_U p_U .
\]
Here and below the vertical bar means orthogonal compression in an orthonormal basis. Write \(Q\) for any active combination. Decompose it parallel and perpendicular to \(M\) in the five-space and put \(Q'=Q_\parallel+Q_\perp/\sqrt c\). For \(M=0\) use \(Q'=Q\). If \(sI=\{Q,M\}/2\), the Clifford identities give
\[
             T Q'T=Q-sI,\qquad T^{-1}Q'T^{-1}=(Q+sI)/c .
\]

On the first equation in (1) use congruence by \(X_U=T((T^2)|_U)^{-1}P_U\), with the inverse acting inside \(U\). This takes its right side to \(p_U P_{U'} Q'P_{U'}\), since \(X_U T=P_{U'}\). On the second use \(Y_U=T^{-1}((T^{-2})|_{U^\perp})^{-1}P_{U^\perp}\), giving \(c p_U P_{U'^\perp}Q'P_{U'^\perp}\). Multiply the two equations by \(r_U,r_U/c\), respectively.

For \(e:U\subset W\) with unit normal \(v\), both \(X_W v\) and \(Y_U v\) are on the transformed difference line, by orthogonality in the two formulas. Their squared lengths are \(a=g_U/g_W\) and \(1/a\), respectively, by the cofactor formula and the complementary minor identity for \(T^{-2}\). The two transformed edge coefficients still agree because
\[
                       r_W a = r_U/(ca).
\]
This proves the unshifted traced equations after the invertible change \(Q\mapsto Q'\). [Verifier 22](../verify_22_shift.py) checks 180 compressed equations and all 16 edges of two rational flags. Omitting the square on the determinant fails on 12 edges.

These transformed equations already imply full character horizontality in the real exterior algebra. Sum the lowerings of \(p'_{U'}\exp(h_{2P_{U'}-I})\) using the two traced equations with their opposite signs. At each edge the scalar two-form of the return wedges to zero with the difference of the slopes, since both use the same complex surface, with the scalar return already of top antiholomorphic degree there. Thus the two exponentials cancel against this return. The two automatic directions and the quaternionic lowering still vanish. Reality and the invariant counts give zero first character, a positive multiple of \(Z\) at index two and the full set of moment conditions. This justification uses no integrality of the new subspaces or weights.

Consequently the masses in the [layer table](LAYER_MASSES.md) hold with \(p'\) in place of \(p\), up to common scale. The [reflection bound](REFLECTIONS.md) gives 3,708 distinct subspaces before or after applying \(T\). The algebraic change here is for the traced equations. No isogeny or transport of the full arrow products by an irrational \(T\) is assumed.

# Closing the two ends to first order

For one fixed choice of the slopes and multiplicity spaces in [the branches](BRANCHES.md), use sufficiently divisible common slope units as specified below. There is a nonempty open choice of the internal arrow labels with the following property. If
\[
 c\in\operatorname{Ext}^1(F_B,F_A),\qquad b_Fc+c b_F=0,
\]
then
\[
                             c=b_F h-h b_F                              \tag{1}
\]
for an actual degree-zero map \(h:F_B\to F_A\). Hence the terminal-to-source block of **every** infinitesimal perturbation satisfying the square equation can be eliminated by a change of basis. All other infinitesimal blocks can be varied at the same time. The conclusion is about the indicated block. It does not assert rigidity of every arrow.

We work on the Gaussian torus, on the input side of the common inverse. The tensor indices and multiplicities are unchanged. We choose one common integral realization at the outset. The result concerns an open set of labels. Special alignments outside it can behave differently.

## Separating two-step products with one prescribed factor

Write \(P_v=vv^t\) for a primitive integer vector \(v\). Ratios of the additive lines have spatial matrix \(aP_v\) in degree one, apart from loops. The line comes from the two elliptic coordinates obtained by applying \(v^t\) in both groups. Its label space is the degree-one cohomology on this quotient surface with degrees \(a,-a\) in integral units. Tensoring by the spectator lines identifies the labels at every occurrence of the ratio. We choose the additive lines using the same rigidification throughout.

Consider a fixed matrix \(D\) of rank two decomposed as
\[
                       D=aP_v+bP_w .                                   \tag{2}
\]
Use rational units first. The two lines of directions are independent. Specifying just \(\mathbb R v\) determines \(aP_v\), since the two-dimensional determinant of \(D-xP_v\) has a unique zero. In particular two different unordered decompositions have **no** direction in common. For a given \(D\) we consider only decompositions where at least one of the factors has a label from \(b_F\). There are finitely many such decompositions, and only finitely many relevant \(D\)'s for the prescribed vertices.

Let \(J=\operatorname{span}(e_1,e_2)\) be the fan plane. For now consider \(\operatorname{im}D\cap J=0\). Denote the space of assigned internal labels for each oriented ratio by \(U_v\subset E_v\), where \(E_v\) is the full Ext space. This notation includes the signed step length specified by (2). Use \(U_v=0\) if no such label is assigned. For the decomposition (2) the possible mixed products are in the image of
\[
                       U_v\otimes E_w+E_v\otimes U_w .                 \tag{3}
\]
The whole tensor \(E_v\otimes E_w\) maps injectively by [the independent quotient calculation](TURNS.md). We now show that the images (3) for the different unordered decompositions are in direct sum for an open choice of the \(U_v\).

Choose an integer \(m>0\) clearing all denominators, including those of the step lengths for primitive directions. In (2) denote by \(l_v\) a rational vector satisfying \(v^t l_v=1,\ w^t l_v=0\). Then \(D l_v=a v\). For assigned directions \(v,v'\) in two different decompositions of this \(D\) we have
\[
                          l_v^t D l_{v'}\ne0 .                         \tag{4}
\]
Otherwise \(v\) lies in the line of \(\operatorname{im}D\) killed by \(l_{v'}^t\), which is the other direction in that decomposition. This contradicts uniqueness.

Choose one sufficiently large prime \(p\). Avoid the finitely many divisors of the denominators of the \(l_v\)'s and the nonzero numerators in (4), and require the nonzero \(ma\)'s to be units modulo \(p\). Avoid prime divisors of \(m\) as well. Use the actual slope units \(mp\). Choose distinct \(\lambda_v\bmod p\) for the finitely many unoriented directions of the internal one-direction factors. For a label on the \(v\) surface use the eigenspace of one lift of translation by
\[
                         ((1+i\lambda_v)/p,\ 0).
\]
Choose one eigenvalue for **all** the assigned labels at each fixed signed length. There is enough room. The surface cohomology has dimension \((mpa)^2\) and each of the \(p\) eigenspaces has dimension \((ma)^2p\). Indeed a lift can be scaled to order \(p\), and a translation with nontrivial commutator permutes its eigenspaces transitively. Take the opposite labels in a nonpairing eigenspace for the reverse lift, using the dual action under the perfect product pairing. Thus the return conditions in the branch construction still hold.

For clarity, we compute the needed commutator. For an integral symmetric matrix \(pD_0\) on the first elliptic group take the multipliers for \(z\mapsto z+n+i r\) to be
\[
             \exp\big(\pi p r^tD_0r-2\pi i p r^tD_0 z\big).
\]
They are multiplicative in the matrix. A translation by \((u+i s)/p\) lifts by multiplication by \(\exp(-2\pi i s^tD_0z)\), as follows by taking the ratio of the multipliers. The commutator with the lift for \(u',s'\) is a \(p\)-th root with exponent \(s'^tD_0 u-s^tD_0u'\), up to reversing the convention for actions on cohomology. The same calculation in one coordinate gives the surface eigenspace count. For the underlying pullback and tensor rules see also [Moonen, Chapter VIII, Proposition 8.6](https://www.math.ru.nl/~bmoonen/BookAV/ThetaGr.pdf#page=2). The second elliptic group has the opposite form and is left fixed in these translations.

On the endpoint cohomology for \(mpD\) use translation of the first group along \(l_v(1+i\lambda_v)/p\), interpreting rational coefficients modulo \(p\). It acts as the selected translation on the first surface of (2) and trivially on the other. Thus \(U_v\otimes E_w\) maps into a single character space of an endpoint operator \(T_v\). Two choices of lift differ by a scalar and have the same eigenspaces. Inside one decomposition the two operators commute. Across different decompositions the commutator exponent is, up to sign,
\[
                  m(\lambda_{v'}-\lambda_v)l_v^t D l_{v'} ,
\]
nonzero modulo \(p\). These calculations apply to the actual cohomology of the lines, with no condition on the new closing labels.

Normalize all the operators to order \(p\) and use an invariant Hermitian norm, obtained by averaging over the finite group they generate with their scalar commutators. Between two character spaces from different decompositions the product of orthogonal projections has norm at most \(p^{-1/2}\). Indeed the powers of one operator send a fixed eigenspace of the other to pairwise orthogonal eigenspaces. The character projector averages those powers with coefficients of absolute value \(1/p\). Within one decomposition the two projections commute, so a vector in the sum splits orthogonally into a vector in the first space and one in the second. Cauchy-Schwarz bounds the cross pairing between two such sums by \(2/\sqrt p\) times the two norms. For \(s\) unordered decompositions choose \(p>4(s-1)^2\). Expanding a squared norm now proves directness of the sum of all these spaces, hence of (3).

The directness remains true on an open set of the label choices. Indeed the dimensions in (3) are fixed by the label counts, and full column rank for their combined images is open. For each pair of opposite ratios the space of choices of independent labels with the stated vanishing pairings is irreducible. Choose one frame freely, then choose an independent frame in the annihilator. We can therefore impose these finitely many open conditions together with the earlier nonempty open conditions, including the singleton translation tests of [the branches](BRANCHES.md). We need no such separation for planes meeting \(J\), where the designed fan cancellations could conflict with it.

[Check 106](receipts/106_labels.json) computes all commutator exponents on four rational decompositions of a plane and detects coincident translation parameters. It also builds a 25-dimensional representation of the translation operators with fifth roots in the field of eleven elements. The two sums of commuting character spaces each have dimension nine. Their joint rank is 18, dropping to 17 when all translation directions coincide. This is a finite algebra test of the projection identities. The norm argument is over the complex numbers.

## Derivations of the spectator matrices

Write \(X_\alpha\) for each coefficient of \(b_F\) aggregated by ratio and label, and \(Y_\alpha\) for the corresponding coefficient of \(c\). Extend each label list to a basis, including zero \(X_\alpha\)'s as necessary. A nonzero \(X_\alpha\) changes the spectator slope by its ratio matrix \(M_\alpha\). A nonzero \(Y_\alpha\) changes it by \(M_\alpha-\Delta\), where \(\Delta=A-B=3I/2\). Indeed (1) of [the periodic calculation](PERIODIC.md) includes both offsets. We use the direct-sum grading on matrices given by the difference \(V_t-V_s\) of spectator slopes. Products add grades, including when many indices have the same slope.

When the directions of \(\alpha,\beta\) have independent images modulo \(J\), the mixed equation implies
\[
              [X_\alpha,Y_\beta]+[Y_\alpha,X_\beta]=0 .               \tag{5}
\]
Their plane misses \(J\). By (3) the unordered decomposition vanishes separately. Product injection and the odd sign give (5) on every pair of labels. Each term contains exactly one assigned label. These are ordinary commutators of coefficient matrices. No equation is assumed for two directions with proportional images in the quotient.

Partition the 116 one-direction factors outside \(J\) by their image line in \(\mathbb R^8/J\). Call a group \(i\), and write \(W_i\) for the three-dimensional inverse image of that line. Their operators generate the full matrix algebra \(\mathcal M_i\) of that tensor factor, by the matrix-unit choice. Different groups commute. For each \(i\) substitute \(X_\alpha+\epsilon Y_\alpha\), \(\epsilon^2=0\), in every polynomial relation among its generators. The first variation of a zero relation commutes with **all** other \(\mathcal M_j\) by (5). Its matrix entries can therefore change only the indices of group \(i\) and those of the factors in \(J\). Their slope differences are supported on \(W_i\).

On the other hand the relation splits into homogeneous zero relations of grades \(D\) supported on \(W_i\). In each, its first variation has grade \(D-\Delta\), since precisely one factor has changed. This cannot be supported on \(W_i\). Thus the variation is zero. This proves that substitution defines a derivation on \(\mathcal M_i\) with values in the endomorphisms of the whole tensor product. By (5) the substitutions for different groups commute modulo \(\epsilon^2\), so this gives a derivation \(d\) on their tensor product, itself a full matrix algebra.

Such a derivation is inner also with these larger coefficients. For matrix units \(e_{ab}\) of the product put \(K=\sum_i d(e_{i1})e_{1i}\). The product rule gives \([K,e_{ab}]=d(e_{ab})\). Keep just the grade \(-\Delta\) part of \(-K\) as \(h\). It satisfies \(X_\alpha h-h X_\alpha=Y_\alpha\) for the selected generators, by their grades. Grade \(-\Delta\) makes \(h\) a map between **equal actual lines** from the terminal to the source, so it is a legitimate degree-zero change.

Subtract \(b_F h-h b_F\) from \(c\). The result still solves the equation because \(b_F^2=0\). Its selected \(Y_\alpha\)'s are zero. Now take any residual nonloop label outside \(J\), even an unassigned one. Its coefficient commutes with every group away from its own image line by (5), so the same grading forces it to vanish. The remaining directions are inside \(J\), and [the proper-subspace argument](PERIODIC.md) kills that residual including loops. This proves (1).

[Check 107](receipts/107_closure.json) counts 77 groups, with 56 singletons, 15 pairs and six groups of five factors. It also solves the full mixed linear equations on binary tensor examples with three through six coordinates. The one-dimensional kernel in each case is the displayed basis change. Dropping the equations of one coordinate raises the kernel dimension to four. The proof above does not impose those small dimensions or binary levels.

The result is local to the given internal systems with the indicated open label condition. A formal curve could use changes at intermediate stages before acquiring a closing block. The first-order calculation by itself does not exclude that possibility.

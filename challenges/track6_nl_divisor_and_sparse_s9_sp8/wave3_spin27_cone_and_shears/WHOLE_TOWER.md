# The integral tower on the full intersections

Let \(A=\mathbb C[[t_0,\ldots,t_6]]\), \(P=t_0\cdots t_6\) and \(R_h=A/(P^h)\). There is a choice, made once, of a positive integer \(b\) and compatible **integral**
\[
        \xi_h\in K_0(\mathcal B_{R_h}),\qquad
        \det\xi_h=\mathcal O,\qquad
        (\xi_h)_{\mathbb Q}=b\sigma_{R_h}(Z).                           \tag{1}
\]
Thus each has central character exactly \(bZ\). The rational normalization is that of [the full union](WHOLE_UNION.md). The [rank reduction](INTERLEAVE.md) gives one bundle of exact class \(5+\xi_h|_{\mathcal X}\) over each fourfold and one of class \(17+\xi_h\) over each abelian scheme, for all \(h\) with the same \(b\). The representatives may differ with \(h\).

There is also a reverse implication that applies to the **whole** tower. Use the ordinary class criterion from [the Gaussian projector](GAUSSIAN_PROJECTOR.md), namely the existence of a rational K-class on the abelian scheme over \(A\) with central second character \(aZ+c'\theta^2,\ a\ne0\). The equivalent version on the fourfold suffices. Then the following conditions are equivalent.

1. The ordinary class criterion holds.
2. For some one integer \(m>0\), one bundle of rank five on \(\mathcal X_A\) restricts to the exact integral class \(5+m\xi_h|_{\mathcal X}\) at **every** \(h\), and one of rank 17 on \(\mathcal B_A\) does the same for \(17+m\xi_h\). Both have trivial determinant.
3. For one fixed positive multiplier, the indicated rank-five classes on arbitrarily high \(R_h\) admit representatives with uniformly bounded central maximal slope.
4. For one fixed positive multiplier, the same holds after replacing \(R_h\) by the earlier joined bases \(S_h\) and taking the restrictions defined below.

One can even allow the fourth condition on point jets, or use [the sublogarithmic rate](LINEAR_COST.md) there. The test can use an arbitrary fixed positive coefficient of \(Z\) with the prescribed central character. There is no need to identify a K-class for those last tests. The conclusion concerns the normalized choice (1), after a fixed multiplier. It does not assert that every earlier choice of branch class came from the same normalization.

## Controlling the first derived limit

Write \(K(C)\) for the integral K-theory spectrum of \(\mathcal B_C\). Put \(G=\operatorname{holim}_h K(R_h)\) and \(T=[2]^*\). The fibers \(K(R_h,R_1)\) are rational spectra by [nilpotent rigidity](FIXED.md). They are rational also after the homotopy limit. Comparing the two fiber sequences over the constant \(K(R_1)\) therefore gives
\[
            G_{\mathbb Q}\simeq\operatorname{holim}_h K(R_h)_{\mathbb Q}.
\]
Use the natural Adams weight-two summand of spectra as in [the earlier tower](TOWER.md), by [Elmanto and Morrow, Theorems 4.10, 4.13 and 4.14](https://arxiv.org/pdf/2309.08463#page=22). We claim that on
\[
         \pi_0\operatorname{holim}_h K(R_h,R_1)_{\mathbb Q}^{(2)}
\]
the following polynomial acts as zero:
\[
                  W(t)=(t-1)(t-2)^5(t-4)^7(t-8)^3.                   \tag{2}
\]
The calculation accounts for singularities already on \(R_1\).

For \(C=R_h\), let \(J(C)\) denote the absolute derived de Rham complex of \(\mathcal B_C\) truncated to Hodge degrees below two, over \(\mathbb Q\). It has graded pieces \(\mathcal O\) and \(L_{\mathcal B_C/\mathbb Q}[-1]\). Its fiber under restriction to \(R_1\), in hypercohomological degree \(3-j\), computes the relative homotopy group in degree \(j\) of the indicated summand. This is the nilpotent difference of the motivic comparison above. In particular we retain the degree minus one part of the base cotangent complex.

Indeed \(A\) is regular and geometrically regular over \(\mathbb Q\), hence a filtered colimit of smooth algebras by [Popescu's theorem](https://stacks.math.columbia.edu/tag/07GC). Its absolute cotangent complex is its flat module of differentials in degree zero, by passage to that colimit. Since \(P^h\) is a nonzerodivisor, transitivity for the quotient represents \(L_{C/\mathbb Q}\) by
\[
     \left[(P^h)/(P^{2h})\longrightarrow\Omega^1_{A/\mathbb Q}
                                      \otimes_A C\right]
\]
in degrees minus one and zero. No claim of injectivity of this map is needed.

Use the transitivity triangle for the smooth abelian scheme and its free invariant relative differentials. In degree \(a\) the four terms contributing to \(J(C)\) have multiplication exponents
\[
                  a,\quad a,\quad a-1,\quad a .
\]
In order they come from structure cohomology, the conormal term on the base, absolute base differentials and relative differentials. Here exponent \(s\) denotes scalar \(2^s\). Indeed \(H^q(\mathcal O)\) has weight \(q\) and relative one-forms contribute one further unit of weight. These structure cohomology groups are free and commute with base change, so tensoring by the base modules gives the same estimate. Exact triangles give the product of the corresponding annihilators without a splitting assumption.

For the fiber at degree \(a=3-j\) include also the four exponents for \(a-1\) at \(R_1\). This gives the following two rows, including multiplicities.

| Part of the Milnor sequence | Exponents |
| --- | --- |
| \(\lim^1\pi_1\) | \(0,1,1,1,1,2,2,2\) |
| \(\lim\pi_0\) | \(1,2,2,2,2,3,3,3\) |

Each row annihilator works at every level, hence on the indicated limit. Multiplying proves (2). The singular conormal term accounts for the additional factors compared with a calculation on smooth disks.

## A unique rational class and one fixed integer

By the Milnor sequence, the compatible rational classes of [the full union](WHOLE_UNION.md) lift to some \(z'\in\pi_0 G_{\mathbb Q}^{(2)}\). Put
\[
                          z=W(T)z'/W(16).
\]
It has exactly the same evaluations, since each has multiplication eigenvalue 16. Moreover \((T-16)z'\) vanishes on \(R_1\), hence comes from the relative group killed by (2). Thus \(Tz=16z\). The same argument shows that \(z\) is the **unique** element of this weight and eigenvalue with the given restriction to \(R_1\), including the possible first derived limit.

Choose \(d>0\) such that \(dz\) is the rational image of \(x\in\pi_0 G\). Such an integer exists because we rationalized the one spectrum \(G\). Let \(x_h\) denote its compatible evaluations. Set
\[
                  \xi_h=(\psi^2-2)x_h,\qquad b=2d.
\]
These operations are integral on \(K_0\). The determinant of \(\psi^2 x_h\) is \((\det x_h)^2\) by the splitting principle. This proves triviality, without a choice of line torsion orders for different \(h\). All ranks are zero and the rational class is as in (1). This finishes the unconditional construction.

## The return to exact integral classes

If the ordinary criterion holds, the push and Fourier calculation at the beginning of [the Gaussian proof](GAUSSIAN_PROJECTOR.md) supplies a rational ordinary class on \(\mathcal B_A\) with central second character \(Z\). Apply [the tensor normalization](NORMALIZED.md) on \(A\) to obtain \(\sigma_A(Z)\). Its image in \(\pi_0 G_{\mathbb Q}\) is of Adams weight two, has multiplication eigenvalue 16 and restricts to the normalized class on \(R_1\). By the uniqueness just proved its image is \(z\).

Choose \(q>0\) and \(u\in K_0(\mathcal B_A)\) representing \(qd\sigma_A(Z)\) rationally. The difference of its image in \(\pi_0 G\) and \(qx\) is torsion. Take \(s>0\) killing that **one element**. Then \((\psi^2-2)su\) has trivial determinant and evaluates to \(m\xi_h\) for every \(h\), where \(m=sq\). Apply the rank reduction once on \(A\), also after restriction to the fourfold. This proves the second condition. It gives the third by restriction.

To define the earlier joined classes on \(S_{L,j}\), restrict \(\xi_k\) for any \(k\ge j\) with \(7k\ge L\) by [the actual map of rings](WHOLE_UNION.md). The result is independent of \(k\) by compatibility. In particular choose \(y_h\) on \(S_h=S_{h,1}\) this way. A bounded subsequence over \(R_h\) gives the fourth condition by restricting to \(S_{7h}\). The fourth implies the first by restriction to point jets and [the boundedness argument](GAUSSIAN_PROJECTOR.md). This proves the equivalences and the variant by [the rate calculation](LINEAR_COST.md).

The full union and the integral comparison strengthen the earlier choices. They do not yet give bounded maximal slope for the constructed sequence. Equality of K-classes does not identify the central bundles. This distinction remains necessary for the analytic family.

[Check 257](receipts/257_whole_tower.json) tests the two rows, their annihilator on nonsplit extensions, determinant correction, and the uniform torsion calculation.

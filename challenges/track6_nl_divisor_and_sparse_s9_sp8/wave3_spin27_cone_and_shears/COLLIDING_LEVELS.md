# How many rational polar twists must converge together

The [integer-twist obstruction](FOURIER_LEVELS.md) has a version allowing unbounded denominators. It applies to a sequence of three-term monads on \(X\), with the same output character \(5+bZ|_X\), \(b>0\). Allow rational polar twists \(v\) of blocks with the small bounds from [the two-sided interpolation](SMALL_PUSH.md), in the sense of (1) in [the real limit argument](REAL_LEVELS.md) before taking a limit of \(v\). The error after removing the specified \(v\) tends uniformly to zero. At each \(v\) require the signed character upstairs to have the form
\[
                     e^{v\theta}(r_v+b_v Z).                           \tag{1}
\]
Here \(r_v\) is the integer signed rank. The input terms at this twist are actual bundles on \(B\) before restriction. Sums and extensions are allowed, with a filtration of each term on \(X\) ordered from high subobjects to low quotients. The maps need only satisfy the monad conditions on \(X\). Condition (1) holds for the shifted push inputs with a semihomogeneous rational polar factor, if its normalized character is \(e^{v\theta}\). There is no bound on the ranks, signed coefficients or range of exponents.

If \(\mu_{\max}(V)\) is bounded along a subsequence, there must be at least **15 distinct twists converging to one finite value** along a further subsequence. In particular a uniform bound of fourteen on the number of twists in any interval of some fixed positive length forces divergence. With a locally bounded number of twists the contributing limit in this conclusion is rational.

For the improvement to **17**, assume that at every rational limiting value \(\lambda\) in the finite part of the sequence, within its group of converging twists,
\[
           \sum b_v(v-\lambda)^{13}=\sum b_v(v-\lambda)^{14}=0 .       \tag{2}
\]
Here and below first pass to subsequences where the relevant finite lists converge. The assumption can instead be made by requiring that all nonzero \(b_v\) occur in a fixed discrete set with no accumulation in a bounded interval. Then only \(v=\lambda\) can contribute to these sums. The assumption (2) matters. At the last two degrees the two character terms in (1) cannot be separated just by comparing the cohomology of the complex.

## Passing to the limit of a finite group

Suppose the claimed collision fails for \(N+1\) twists, where \(N=14\) or \(16\). On each compact interval the number of distinct twists is uniformly bounded, after discarding finitely many terms. Otherwise subdivision into arbitrarily short intervals and compactness would give the collision. Pass to a subsequence with limiting sorted lists on a sufficiently large compact interval. Remove all terms beyond fixed high and low cuts in gaps of these lists. The cuts can be chosen in fixed intervals beyond the two slope bounds used in [the end removal argument](FOURIER_LEVELS.md). Indeed Hom and first Ext from any of the removed high terms to the output vanish by the same two-step coresolution. The gap to all retained twists is fixed and positive, so Hom and first Ext in the downward direction across the cut also vanish for sufficiently small errors. This works for the entire high subcomplex at once. The dual argument works below. The remaining monad has the same output. Its levels converge in finitely many groups, at most \(N\) distinct twists per group.

For each limiting value \(\lambda\), take the ambient graded complex \(P_l\) of that group at member \(l\), **without** untwisting. The maps preserve the successive groups by the gaps. Lifting the terms within a group and the maps with their zero product to \(B\) works by the same negative Koszul calculation as for one integer level. The twist width of the group, including both errors, tends to zero and in particular is smaller than \(t\). Each \(P_l\) forms a bounded family of complexes. To see this, for the highest remaining group choose a fixed rational number \(w<\lambda\) above the next lower group and with \(\lambda-w<t\). For the last group omit the lower constraint. In formula (4) of [the Fourier proof](FOURIER_LEVELS.md) use a fixed multiplication cover clearing \(w\) and twist by \(-w\) in original units. The highest group now has positive terms for the cohomology test, all lower ones are negative, and the first negative Koszul twist of the top is also negative. The same truncation recovers the ambient group in degrees \(-1,0,1\). Start with the bounded output, apply inversion, take the trace summand on pushing down, and continue by the same induction on cones. None of these operations requires a bound on the term ranks.

Take a subsequence on which the characters of all the bounded groups are constant. [The real limit result](REAL_LEVELS.md) kills the irrational groups. For each rational \(\lambda\) the character with \(e^{\lambda\theta}\) removed takes the form
\[
               R+U\theta+\tfrac12 V\theta^2+Y Z,\qquad
                         T(V\theta^2/2+Y Z)\succeq0 .                  \tag{3}
\]
In this formula \(R,U,V,Y\) are constant. The sum of the \(Y\)'s is \(b\), by degree-four restriction and the independence of \(Z,\theta^2\). Select a group with \(Y>0\). The block of multiplicity 21 requires \(V\le-8Y<0\).

Clear \(\lambda\) by a fixed multiplication cover of degree parameter \(m\), removing the twist by \(m^2\lambda\). Use \(x=m^2(v-\lambda)\) and absorb the fixed scale into the constants and \(b_v\). Every signed term remains integral in K-theory. For \(k=2,\ldots,14\), the two classes \(\theta^k,Z\theta^{k-2}\) are independent. This follows by hard Lefschetz from the nonzero primitive part, or directly by integration over products of \(k\) coordinates as in [check 194](receipts/194_colliding_levels.json). Hence the signed rank moments on this group satisfy
\[
       M_j=\sum r_v x^j,\qquad
       M_0=R,\quad M_1=U,\quad M_2=V,\quad M_3=\cdots=M_N=0 .         \tag{4}
\]
For \(N=16\) the two additional equations use (2).

## The rank lattice

For any single twist write \(x=p/q\ne0\) in reduced terms with \(q>0\). Then
\[
                                 q^{14}\mid r_v .                     \tag{5}
\]
In fact the diagonal plane coefficients of \(Z\) on the products of two elliptic coordinates are \(-6,-4,-2\), of multiplicities \(8,56,56\). One gets these by counting the skew words through each pair in [the trace normalization](TRACE_BOUND.md). Each coordinate has row sum \(-48\). Omitting two coordinates therefore gives values \(-294,-292,-290\) for \(\int Z\theta^{12}/12!\) on the corresponding fourteenfold. Its Euler characteristic for (1) after the fixed correction is
\[
                        r_v x^{14}+c\,b_v x^{12}
\]
with \(c\) any of those three integers. Subtraction gives \(2 b_v x^{12}\in\mathbb Z\). On the whole sixteenfold \(r_v x^{16}-384 b_v x^{14}\) is integral as well. Multiply by \(q^2\) and subtract the already integral contribution of \(b_v\) to obtain (5). This argument permits signed ranks and unknown denominators in \(b_v\).

## A reciprocal interpolation obstruction

Discard zero signed ranks. Let \(n\) be the number of nonzero \(x_i\) left, fixed on a subsequence, and let \(r_0\) be the signed rank at exactly zero, set to zero when absent. We have \(n\le N\), and \(r_0=0\) if \(n=N\). Put
\[
               u_i=1/x_i=q_i/p_i,\quad a_i=r_i x_i^N,\quad
                             L=\max_i|u_i|.
\]
All \(|u_i|\) tend to infinity. By (4) the moments of \(a_i\) on the \(u_i\)'s through degree \(N\) are
\[
                     0,\ldots,0,V,U,R-r_0 ,
\]
where \(V\ne0\) is in degree \(N-2\). Vandermonde inversion forces \(n\ge N-1\).

If \(n=N-1\), the monic polynomial \(\prod(z-u_i)\) evaluated by this moment functional gives \(U=V\sum u_i\). If \(n=N\), it gives
\[
                    R-U\sum u_i+V\sum_{i<j}u_i u_j=0 .
\]
In either case the limits of \(u_i/L\) cannot all agree after taking a convergent subsequence. Their common limit would have to be \(1\) or \(-1\), contradicting the respective equation divided by \(L\) or \(L^2\). Choose a smallest group with identical normalized limit. Its size \(s\) is at most \(n/2\), hence at most eight. Choose \(i\) in that group maximizing \(|p_i|\).

The moment functional applied to \(\prod_{j\ne i}(z-u_j)\) gives
\[
       |a_i|\,\prod_{j\ne i}|u_i-u_j|\ \le\ C L^{\,n-N+1} .
\]
The numerator is \(|V|\) when \(n=N-1\), and \(|U-V\sum_{j\ne i}u_j|\) when \(n=N\). Every outside difference is at least a fixed positive multiple of \(L\). Every inside difference is at least \(1/|p_i p_j|\ge1/|p_i|^2\). On the other hand (5) gives \(|a_i|\ge |p_i|^{14}/L^{N-14}\). Combining the three estimates yields
\[
                    1\le C' L^{s-13}|p_i|^{2s-16},
\]
which is impossible. This proves both claims.

## What the count leaves open

The count concerns the actual monad. Moment sums alone can have large cancellations with a bounded number of terms. For instance use \(N=16\), \(u_i=a+i,\ 0\le i\le16\), and let \(a_i\) be \(-8\cdot16!\) times the coefficient of degree fourteen of the \(i\)-th Lagrange interpolation polynomial. The denominators divide \(16!\). Then \(r_i=a_i u_i^{16}\) are integers satisfying even the stronger divisibility \(u_i^{16}\mid r_i\), and (4) holds with \(R=U=0,\ V=-8\cdot16!\). These seventeen levels approach zero from one side. This is a rank-moment example only. It supplies neither the primitive inputs nor a monad differential. [Check 194](receipts/194_colliding_levels.json) also tests the divisibility, the two missing moment hazards and the failure with a nonintegral rank control.

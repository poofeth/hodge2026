# What a solution on one period ray entails

For a finite hyperholomorphic presentation the central curvature equation is more restrictive than testing a local scalar moment on the chosen ray. The following argument is in ordinary Ext throughout. It needs no assertion about Zariski closures of images in a period quotient.

## A result on the same multiplicity spaces

Use the [trace bound](TRACE_BOUND.md) and its notation. Let \(z=(z_0,\ldots,z_6)\) have rationally independent entries and \(\sum z_j^2\ne0\), in the marked rational Clifford basis. Assume
\[
                 b^2=-o_{g(z)},\qquad g(z)=\sum z_jg_j .                \tag{1}
\]
Then there is a solution for a Zariski dense set of seven-tuples on the same direct sum. It uses only the old undirected edges and their quaternionic conjugates. In particular it introduces no loops if there were none. For a simple coefficient representation it can be constructed as a formal series through the given solution, up to gauge. For a nonsimple one it suffices to start at the direct sum of its simple factors. An irreducible square-zero presentation with \(c_1=0,\ \operatorname{ch}_2=aZ\) has the same conclusion, starting at zero **period parameter** with its given \(b\).

The assertion uses rationality of the Chern characters in the Gaussian marking. In fact it suffices for each factor to have coefficients in \(\mathbb Q(i)\) up to a common scalar in each degree. Real Chern characters obtained after a formal rational central twist can also be used. In the symmetric chart with two automatic lowerings, only the five active coefficients need to be varied in the conclusion.

### Step 1. Every simple factor is already horizontal

A composition series for the arrow matrices makes the square block triangular. Its diagonal factors still satisfy (1), since the central Atiyah evaluations are the same on every copy. Work on one of these factors. For any central word \(w\) the scalar trace of \(b^2w\) vanishes by moving the first odd \(b\) around the trace. Consequently (2) of the trace bound gives
\[
                   N_{g(z)}\operatorname{ch}_k=0
                   \quad\text{for every }k .
\]
Reality adds the conjugate upper block \(-g(\bar z)\). Twice bracketing with the lower block puts the lowering by the following Clifford product in the stabilizer of each character,
\[
 g(z)g(\bar z)g(z)=(z\cdot z)g(\bar z)-2(z\cdot\bar z)g(z).
\]
Thus \(N_{g(\bar z)}\) also annihilates every character. A Gaussian rational row vanishing on \(z,\bar z\) must vanish, since conjugating its second equation separates its real and imaginary rational rows on \(z\). Apply this to each coefficient row of the lowering equations. All seven \(N_{g_j}\) kill every \(\operatorname{ch}_k\).

The only spin-invariant in degree two is the polarization, which \(N_I\) does not kill. In degree four use the two invariants in the trace bound. It follows that \(c_1=0\) and \(\operatorname{ch}_2=aZ\) on this factor, possibly with \(a=0\). Even the uncontracted scalar classes \(\operatorname{tr}(o_j o_k)\) vanish, by applying the trace identity twice. Since each \(o_j^\natural=o_j\), this gives \(\mathcal Q(b^2)=0\). In the square-zero alternative at the origin the horizontality follows directly from equality in the bound.

### Step 2. The equations are soluble with independent parameters

Balance the factor as in the trace bound and set \(d=[b,-]\), \(d'=[b^\natural,-]\). We have \(d^2=(d')^2=dd'+d'd=0\), and \(o_j=dd'h_j\). We use the following short consequence of the same norm calculation. If \(y\in\mathcal A^2\) is \(d\)-closed and \(d'\)-exact, then
\[
                             y=dd'h
\]
for some \(h\in\mathcal A^0\). Indeed \(\Lambda y\) has zero trace. Solve \(\mathcal L h=\Lambda y\) on the traceless subspace. The difference \(r=y-dd'h\) is primitive, \(d\)-closed and \(d'\)-exact. Then \(r^\natural\) is \(d\)-exact, so \(\nu_2(r r^\natural)=0\) by cyclicity. Primitivity gives \(r=0\).

Take seven independent formal parameters \(t_j\). Seek \(\delta\) of positive order in the image of \(d'\) with
\[
              d\delta+\delta^2+\sum t_j o_j=0 .
\]
Start with \(-\sum t_jd'h_j\). If the equation holds to order \(k-1\), the degree \(k\) error is \(d\)-closed by the graded Bianchi identity, since the desired square is central. It is \(d'\)-exact as well. Indeed \(d\delta\) is \(d'\)-exact by anticommutation, and \(\delta^2=d'(u\delta)\) if \(\delta=d'u\). Apply the preceding argument coefficient by coefficient and subtract \(d'h\) at order \(k\). Induction gives the desired series. All new coefficients are commutators of \(b^\natural\) with vertex matrices. This proves the support assertion and allows the factors to be assembled by direct sum.

One may work in the fraction field of the formal power series ring. The entries of \(z+t\) are algebraically independent even over \(\mathbb C\). The solution equations on the allowed spaces are finite polynomial equations, so projection is dominant and contains a nonempty Zariski open subset over \(\mathbb C\). For the exclusion below the fraction field alone suffices. This conclusion does not require a single linear pencil of arrows, or require the same numerical matrices at every period.

## Application to the mixed-length test

In the symmetric chart use \(\epsilon'=J\otimes I_8\), lowerings \(-iX\otimes I_8,J\otimes I_8,-iH\otimes C_j\), and
\[
              C_j=XII,ZII,JJI,JXJ,JZJ .
\]
On a slope \(H\otimes S\) with \(S\) real symmetric the first two obstructions vanish, while the last five test \(C_j S+S C_j\) in the mixed scalar two-forms. The single direction in the mixed-length example can be taken with active coefficients \((x,1,y,iy,ix)\). Their squared sum is one. Take \(x=\alpha,\ y=\alpha^2\) for \(\alpha^3+\alpha^2-2\alpha-1=0\) real, and the inactive coefficients \(i,\sqrt2\). The seven entries are rationally independent since the cubic is irreducible and its real field excludes \(\sqrt2\). The full squared sum is 2. The null-active conic in Wave 2 also meets the two hypotheses with its two inactive coordinates.

For the displayed 107 labels of the mixed example the quadratic residual is
\[
         R_v=\operatorname{diag}(64,0,64,64,64).
\]
Its evaluation vanishes on that active tuple. Under independent variation, the derivative in the first active coordinate is \(128x\ne0\). In particular these labels cannot be the generic plane traces. This derivative alone would leave open a change of labels in a formal solution. [The incidence argument](CONORMAL.md) excludes all generic labels under the conormal hypotheses, with arbitrary multiplicities. Thus the choice of this special ray cannot repair that construction. The argument applies as well to starting with a square-zero irreducible equality case on those spaces.

A dense-ray equation on a general finite hyperholomorphic presentation still has to be solved in its actual Ext algebra. The result above provides a necessary generic test. It gives no general exclusion of such equations.

# Unramified Spin(2, 7) period-slice extensions: 4-of-7 (rank 96) and 5-of-7 (rank 2,700)

**Latest update, 2027-01-01 UTC (`5 / 7` period directions reached, `2 / 7` remaining).** Replacing the 2D row flags below with `48` rational subspaces of the 4D `D_4` lattice (`144` edges, `228` index-1 saturated diamonds, Poincare-transformed to projectively flat bundles of total block rank `448` and pulled back across `6` embeddings into `R^8` plus `12` neutral lines) produces an ordinary filtered vector bundle of **rank `2,700`** with `c_1 = c_3 = 0` and `ch_2 = 512(Xi + L^2)` that lifts formally **without ramification across `5 / 7` independent `Spin(2, 7)` period coordinates** (`0 -> 2 -> 4 -> 2 -> 5` across matched rank-2,700 presentations, with defect-1 transverse determinant on `X_4 subset B` carrying `-512 P_0 / 5`). See the final section `# A five-dimensional period slice from subtori and their annihilators` at the bottom of this document and run `python3 -B challenges/track6_nl_divisor_and_sparse_s9_sp8/verify_spin27_fiveplane_subtorus_bundle.py`. Two `Spin(2, 7)` directions remain obstructed (`1,158` full-rank `8 x 8` slope gaps).

**Earlier baseline in this note (`4 / 7`, rank `96`).** On a marked Gaussian member of the residual spin family I constructed an extension whose second Chern character is \(32(\Xi+L^2)\). Its determinant on a smooth complete-intersection fourfold has one independent relation among its nodes. That relation detects the required primitive class. The extension and the determinant move in **four independent period directions**, compared with zero for a matched split control. Three independent obstructions remain. This does not establish algebraicity at a general point of the seven-dimensional family or on the specified residual Mumford curve.

The best next decision is to keep the coupled degree-one extension construction and freeze the particular 96-line lists for further period motion. The unsolved equations on a separate, fully Hodge-invariant positive bundle are products of two arrows in independent directions. The mathematical arguments below have not received independent peer review. The numerical certificates verify the displayed finite identities. There is no formal proof of the geometric assertions in a proof assistant.

## What changed on the fourfold

Write \(\theta=-iL\) for the real principal polarization in the marked frame, \(Z=\Xi+L^2\) and \(P_0=5\Xi-3L^2\). The three tests use the same abelian sixteenfold \(B\) and the same \(X\) cut by twelve divisors of degree \(t\theta\). Each uses 96 general sections after twisting by \(a\theta\), with \(a=12t+24\). In each case the untwisted bundle has rank 96, zero first and third characters, and second character \(32Z\). The kernel-line resolution supplies a divisor whose pushforward has primitive part \(-32P_0/5\) on \(X\).

| Presentation | First-order period dimension | Period directions after allowing ramification | Defect | Gain for the prescribed class |
|---|---:|---:|---:|---:|
| Scaled split Clifford lines | 0 | 0 | 1 | 1 |
| Six-line groups before extension | 2 | 4 | 1 | 1 |
| Twelve nonsplit extensions and 24 neutral lines | **4** | **4** | 1 | 1 |

The two extra motions in the last row come from cancellation between actual Yoneda products. The proof uses two different intermediate paths and checks the degree-two isogeny of the row lattice as well as the unimodular case. The remaining lines obstruct the other three periods. At the largest tested cut \(t=168\), twist \(a=2040\), all three have the same
\(1,296,308,007,820,386,138,652,321,180,149,217,649,468,131,012,161,531,858,124,800\)
nodes by intersection theory. The dimension comparison is independent of the enormous node count. The tests use formulas for general sections. They do not list those nodes or construct a numerical sample of that size.

Read [the four-plane proof](FOURPLANE.md) for the multiplication rule, simultaneous extension, exact period ranks and link to the nodal test. The [path checks](receipts/20_fourplane.json) and [matched intersection and obstruction checks](receipts/21_detector.json) include the faults and scales. The [determinant lifting proof](DETERMINANT.md) identifies where equisingular deformation forces a bundle lift. Its first example is in smaller unscaled units.

## Two exact ways to recognize propagation

1. **Bundle test.** For a hyperholomorphic starting bundle on the flat torus, write \(o_A\) for its degree-two Atiyah obstruction in the linear period direction \(A\). A formal bundle lift on that ray after \(t=s^2\) exists exactly when \(b^2=-o_A\) for some \(b\) in degree-one Ext. Even arbitrary finite ramification cannot avoid this equation. A dense set of soluble directions for one fixed central bundle with the desired second character would suffice. [The all-orders proof](CURVED.md) constructs the recursive correction. The nonsplit four-plane example uses an additional weight argument to remove the base change.
2. **Fourfold test.** For a sufficiently ample nodal divisor on \(X\), two coboundary lifts using the first jet give one quadratic evaluation column \(Q_{i^*P_0}\) at the nodes. Appending it to ordinary adjoint evaluation gains one rank exactly when the prescribed class pulls back nontrivially to the resolved threefold. At a very general spin period, existence of such a jump is equivalent to algebraicity of the primitive line. The converse there can even use a defect-one determinant. At special periods extra primitive classes can occur, so a nonzero pairing on its own is insufficient. [The jet and Gysin proof](GYSIN.md) explains both implications. In the moving example we identify the pushed class itself.

These tests address different missing inputs. The bundle test needs a coupled multiplication identity. The fourfold test needs one singular divisor with the specified jump at a sufficiently general point. Neither assumes that the ambient fourth cohomology is generated by divisors.

## How far the trace and the seven equations go

The [marking](receipts/01_fixture.json) gives a rational change of basis from the specified trace form over \(\mathbb Q(\zeta_7)^+\) to two positive and seven negative squares. The supplied arithmetic and slice data are treated as inputs. The Gaussian product is a control fiber in the seven-dimensional domain up to isogeny. It need not lie on the residual curve. No use is made of the 13-dimensional carrier, the saturated construction or scalar-branch curves.

[The full trace calculation](TRACE.md) gives a direct commutator proof for arbitrary Ext inputs on perfect complexes. It includes fixed flat twists. In the stated convention
\(\sigma_q(o_A x)=N_A\sigma_{q+1}(x)\).
The first slice on degree 14 detects \(o_A\) by Serre duality. The degree-two test has the same force if the required scalar Lefschetz map is onto. The proof does not replace an arbitrary Ext class with a Hochschild class. The [projector control](receipts/10_trace.json) has zero virtual character and a nonzero first-slice test of squared norm 28.

* The supplied \(q=0\) counts are 120 and 120. At \(q=1\) the smaller kernel has dimension 543 inside 1,046. For an actual rank-zero complex with zero first character, the smallest central lower bound found for degree-two Ext on the quartic pencil is **426**, at \(\Xi-3L^2\). Equality and a horizontal full character suffice by injectivity. The [pencil](receipts/02_pencil.json) and [higher-degree tests](receipts/09_minimum.json) give the ranks. No such geometric complex was obtained.
* [The stable-bundle criterion](TWISTOR.md) uses the exceptional member \(Z\). A stable bundle at the marked metric with \(c_1=0,\ \operatorname{ch}_2=aZ,\ a\ne0\) would propagate the class by changing the flat hyperkähler metric. Its entire first trace would have dimension **248**. At the level of necessary fourth-character tests the permitted ratio is \(1/36<\rho\le1\). [The metric certificate](receipts/07_twistor.json) and [all-power kernels](receipts/03_packets.json) cover this result. A stable bundle with that character remains missing.
* The [first line design](receipts/04_lines.json) has first trace 3,689, of which 248 directions are compatible. A signed two-term moment filter repairs its character but leaves the obstruction. A [fourth-character minor](receipts/11_moments.json) has determinant \(-2304\). The [low-degree analysis](LOW_DEGREE.md) shows how to balance individual diagonal equations after stabilization, and why the [positive repair](receipts/14_lowslope.json) still fails. The two minimal central algebras have Euler characteristics [6,824](receipts/08_central.json) and [8,770](receipts/09_minimum.json). Extra odd spaces balance those abstract models only.
* A [positive Gaussian construction](GAUSSIAN.md) matches every character through degree 16, gives \(\rho=11/12\), and connects the summands by actual first extensions. A [second symmetric presentation](SYMMETRIC.md) solves every returning matrix block simultaneously with positive multiplicities. The [finite relation module](receipts/17_symmetric.json) has dimension 8,565,960. A smaller [paired construction](receipts/19_ray.json) has the full normalized character \(\exp(8Z)\) and solves all products on three directions. Different rational rotations change the central object.

## Checks and scope

The ordinary evaluation rank alone gave the wrong classification in matched examples of equal defect. The two [Gaussian pairings](receipts/05_gysin.json) differ by 17,920 before degree and factorial factors. In an independent geometric control on a product of four projective lines, I assembled actual evaluation matrices for degrees 1, 2 and 3 over the field with 97 elements. At cover degree 160 the rank is 2,621,337,601. Appending the detecting column gives 2,621,337,602, whereas appending the blind column leaves it unchanged. [The cover experiment](receipts/06_nodes.json) compares a compiled loop with 655,360,000 character visits to four grouped lookups at equal auxiliary space. The operation exponents are four and zero. A direct separable formula is also constant order. This measures that auxiliary rank computation only.

The [five color patterns](receipts/03_packets.json) use matching lower and upper ranks, with integer containment and modular certificates on 40 blocks. Their multiplicity formulas extend through the 32,768th abelian power in the saved table. No large ambient matrix is assembled at that scale. The native kernel is [here](packet_kernel.cpp). The [independent reader](verify_99_replay.py) imports no producer module. It rebuilds ordered exterior products, sparse ranks, arithmetic counts, lattice data and the controls, and rejects in-memory corruptions of the saved results. [Its receipt](receipts/99_replay.json) lists each case. Timings are observations, independent of the proofs.

Run the following commands in this directory with Python 3.11 or later, NumPy, SciPy, SymPy and a C++17 compiler. The gate runs every producer in order, then the standalone reader. To check existing receipts without regenerating them use the second command alone.

~~~sh
python3 -B /Users/punkyrest/Documents/antigravity/hopeful-pascal/.agent_work/20261231_hodge_wave2_full_court_press/gate_wave2_hodge_frontier.py
python3 -B verify_99_replay.py
~~~

[Sequential notes](LAB_NOTES.md) record the changes of construction, failed steps and repairs. [Gate receipt](GATE_RECEIPT.json) records the executable checks. The gate's score counts artifacts. The comparison that matters for propagation is four independent period motions versus zero at matched geometry, with seven required for the full family.



---

# The trace on the entire Ext algebra

This note gives the sign conventions, a direct proof, and the tests in [the report](REPORT.md). All varieties in the proof are over the complex numbers. Ranks mean complex dimensions unless explicitly qualified. We work on one abelian sixteenfold, not a power used to amplify a trace.

## 1. A marked quartic

The [first receipt](receipts/01_fixture.json) gives columns of a matrix \(R\) in the basis \(1,\alpha,\alpha^2\) on each of \(i,j,ij\). For the trace Gram matrix \(G\) of the three coefficients \(a,-2,2a\), where \(a=-11-\alpha+7\alpha^2\), direct multiplication gives
\[
 R^t G R=\operatorname{diag}(1,1,-1,-1,-1,-1,-1,-1,-1).
\]
For a way to find the columns, reduce to the diagonal \(3,6,-91,-182,-273,-546,-2,-2,-2\). The four entries with 91 are a multiple of the norm of the quaternion algebra \((-2,-3)\). The element with coordinates \(1,3,4,2\) has norm 91. Divide its left multiplication by 91. Pair the opposite entries, then pair the four remaining copies of \(-2\). The residual arithmetic classification is the supplied Test 1 input. No Hodge conclusion about cycles follows from this change of basis.

Here is an explicit model of the spin representation used below. Put \(P=H^{1,0}\), \(Q=H^{0,1}\), with bases \(p_a,q_a\), indexed from 0. Write \(T=P^\vee\). Matrices act on basis columns. A map \(A:P\to Q\) gives the degree-zero derivation \(N_A\) taking \(p_a\) to \(\sum_b A_{ba}q_b\) and killing \(Q\). These operators commute. Use
\[
 X=\begin{pmatrix}0&1\\1&0\end{pmatrix},\quad
 J=\begin{pmatrix}0&1\\-1&0\end{pmatrix},\quad
 H=\operatorname{diag}(1,-1),\quad \epsilon=I_8\otimes J .
\]
Read the seven words in the receipt as tensor products, with Z denoting \(H\), then append \(I_2\). The resulting skew matrices \(g_i\) commute with \(\epsilon\) and satisfy \(g_i g_j+g_j g_i=-2\delta_{ij}\). Index the seven from 0. Put
\[
 E=\tfrac12 p^t\epsilon p,\quad F=\tfrac12 q^t\epsilon q,\quad
 L=p^t\epsilon q,\quad D_i=N_{g_i}E,\quad
 \Xi=\sum_i D_i^2-4EF,\quad Z=\Xi+L^2,\quad P_0=5\Xi-3L^2 .
\]
Exterior multiplication is understood. Conjugation sends \(p_a\) to \(\sum_b\epsilon_{ba}q_b\) and \(q_a\) to \(-\sum_b\epsilon_{ba}p_b\). Thus the real polarization in unitary frames is \(\theta=-iL\). This distinction matters for signs. The letter \(P_0\) denotes a cohomology class.

For clarity about descent, this real model can be placed on a Gaussian product. Take \(p_a=dz_a/\sqrt2\) on \((\mathbb C/(\mathbb Z+i\mathbb Z))^{16}\). The complex basis may be rescaled uniformly without changing the endomorphisms. The real Lie algebra generated by the Hodge rotation and the paired lower and upper blocks
\[
 \begin{pmatrix}0&-g_i\\g_i&0\end{pmatrix},
 \qquad \begin{pmatrix}0&i g_i\\i g_i&0\end{pmatrix}
\]
acts rationally in real and imaginary coordinates. The first type has square \(+I\), as does the second. Their commutators give the plane rotation and the 21 compact rotations. Dividing each boost by two gives the spin normalization. In particular these are the real spin matrices of the marked form. Equivalently over the complex numbers the Hodge halves are two copies each of the 8-dimensional spin space of the compact 7-space, and the lowering maps are Clifford multiplication. The rational spin module is unique up to isomorphism here. Indeed the displayed module has complexification twice the 16-dimensional spin module. The latter is quaternionic over the reals of signature \((2,7)\), as one also sees from the commuting multiplicity matrices preserving the stated conjugation. Thus the rational module is simple, and the even Clifford algebra, central simple in odd dimension, has only one simple module. This supplies a Gaussian point up to isogeny. A rational marking identifies the connected period domains. The Gaussian point is a control fiber in the full domain. It need not be on the residual one-dimensional Mumford curve.

Direct substitution gives \(N_{g_j}D_i=2\delta_{ij}F\) and \(N_{g_j}L=0\). The conjugate equations and the Hodge weights show invariance. The forms \(D_i,\theta\) are rational on this marking, and \(EF\) is rational by conjugation in the Gaussian coordinates. Rational scaling of the polarization or of the invariant line just changes the normalization. The notation \(\Xi\) here fixes the generator modulo the polarization square. The invariant dimensions in degrees 2 and 4 are 1 and 2. One can count the trivial character by taking the alternating Weyl sum on exterior weights of two copies of \((\pm1,\pm1,\pm1,\pm1)\), in doubled coordinates. This is also checked in [the fourfold receipt](receipts/05_gysin.json). At a very general period these are the rational Hodge dimensions, since a rational tensor of type \((p,p)\) throughout the domain is fixed by all conjugates of the Hodge circle, which generate the connected simple group. Exclude the countably many proper Hodge loci. At a special point these dimensions can increase.

With contraction dual to \(L\), the images of \(\Xi,L^2\) are \(18L,30L\). Hence \(P_0\) is primitive. In unitary frames its squared norm is 161,280. In particular, for the product principal polarization,
\[
 \int_B P_0^2\theta^{12}=12!\,161280,\qquad
 \int_B P_0\theta^{14}=0.
\]
The first equation uses the primitive star formula, or complementary monomials in a unitary basis.

## 2. The full contraction identity

Let \(C\) be a perfect complex. Take a bounded locally free resolution and its total Dolbeault complex with differential \(d\), including the bundle differential with the total sign. The differential on its graded endomorphisms is \([d,-]\). A global resolution of this kind exists on a smooth projective variety by successive twists and finite local homological dimension. Equivalently the following calculation works locally with descent. The Dolbeault resolution of the endomorphism complex computes Ext. Tensoring exterior forms uses the total grading. The supertrace is the signed trace on diagonal bundle degrees and zero on off-diagonal entries. It kills graded commutators and takes \([d,b]\) to \(\bar\partial\operatorname{str}(b)\).

Choose a smooth connection in the holomorphic directions on each term. Contract with the constant vector \(v_i\) dual to \(p_i\), giving \(\nabla_i\). Set \(z_i=[d,\nabla_i]\), with the common Chern normalization absorbed in the choice of Atiyah class. It is tensorial because the scalar derivation commutes with \(\bar\partial\) in constant coordinates. It is closed since \(d^2=0\). Changing the connection adds a boundary. The first jet extension splits as smooth bundles by the connection. In the split differential the off-diagonal entry is the commutator just written, including the derivative of the differential of the complex. This identifies \(z_i\) with Atiyah evaluation, fixing its sign. If ordinary de Rham classes are used, multiply the Atiyah class by the usual common factor so its exponential trace equals the Chern character. The same factor is then used in the obstruction element and has no effect on vanishing.

For every closed homogeneous endomorphism \(b\) of degree \(d_b\), the graded Leibniz identity gives
\[
 [z_i,b]=[d,[\nabla_i,b]] .
\]
Here \([\nabla_i,b]\) is tensorial. In Ext this proves \(z_i b=(-1)^{d_b}b z_i\), including when \(b\) is another \(z_j\). In particular \(z_i^2=0\). This is the step needed for arbitrary inputs. No assumption that \(b\) is obtained from Hochschild cohomology occurs. The scalar classes in \(Q\) also act by odd central elements.

For an increasing tuple \(I\) write \(z_I\) in increasing product order. With the holomorphic factors first, put
\[
 \sigma_q(x)=s_q\sum_{|I|=q} p_I\wedge\operatorname{tr}(z_I x),
 \qquad s_q=(-1)^{q(q-1)/2}.
\]
The factor \(s_q\) moves the odd Ext entries past the holomorphic entries. Anticommutativity cancels the \(q!\) in the exponential. Thus \(\sigma(1)=\operatorname{ch}(C)\). In particular \(x\in\operatorname{Ext}^d\) goes to bidegrees \((q,q+d)\). Some tensor-product conventions leave out \(s_q\) and change the corresponding action signs.

For \(z_v=\sum v_i z_i\), \(\eta\in Q\) and \(o_A=\sum_i A(p_i) z_i\), one has
\[
 \boxed{\ \sigma_q(z_v x)=\iota_v\sigma_{q+1}(x),\qquad
 \sigma_q(\eta x)=\eta\wedge\sigma_q(x),\qquad
 \sigma_q(o_A x)=N_A\sigma_{q+1}(x).\ }
\]
Indeed, if \(i\) is inserted in position \(k\) of a word of length \(q+1\), moving the final \(z_i\) there has sign \((-1)^{q+1-k}\). Contraction has sign \((-1)^{k-1}\), with the difference supplied by \(s_{q+1}/s_q=(-1)^q\). A repeated letter gives zero on both sides. Moving \(\eta\) past \(q\) entries gives the wedge sign on the other side. Finally \(N_A=\sum_i A(p_i)\wedge\iota_{v_i}\), proving the last identity. Iteration proves the formula for every word and every \(x\).

For a constant first-order change of the complex structure, the scalar Dolbeault operator changes by a linear combination of the \(A(p_i)\partial_i\). Lifting by the chosen connections, squaring to first order gives \(o_A\) up to the choice of sign for the deformation parameter. Changing the lift adds \([d,b]\). Thus vanishing of this Ext class is the first-order equation. A flat finite gerbe twist causes no extra term when the representatives of the twisting cocycle are locally constant. The endomorphisms descend, connections glue by partitions of unity, and scalar changes of chart act trivially on the commutator calculation. A varying gerbe adds its own scalar degree-two term. No untwisted formula for a varying twist is being assumed.

Two consequences explain exactly what a trace test measures.

* If \(o_A=0\), every slice on every input is killed by \(N_A\). Conversely, the \(q=1\) test on **degree 14** alone detects \(o_A\), because \(\operatorname{tr}(o_A x)\) in \(H^{16}(\mathcal O)\) is the perfect Serre pairing after trivializing the canonical bundle.
* On degree two the same test says precisely \(\operatorname{tr}(o_A x)=0\) in \(H^4(\mathcal O)\) for every \(x\). It suffices if some \(\omega^6\) with \(\omega\in H^2(\mathcal O)\) maps \(\operatorname{Ext}^2\) onto \(\operatorname{Ext}^{14}\) by multiplication. It need not suffice for arbitrary complexes. The separate [stable-bundle argument](TWISTOR.md) explains when such a Lefschetz map is available.

The [trace checks](receipts/10_trace.json) include a geometric input outside Hochschild evaluation. For a line \(M\) with class \(D_6\), take \(M\oplus M[1]\) with zero differential. Every even evaluation is the same on both diagonal blocks. Multiplication by \(q_0 q_1\) on just the first block is not. The virtual Chern character vanishes, but this input gives \(2F q_0q_1\) after lowering the first trace. Its squared norm is 28. The test compares all 15 possibly nonzero slices of this input and all bidegree signs on words through degree 16.

## 3. The full pencil and sufficient small dimensions

Write \(\chi_t=\Xi+tL^2\), after dividing by a nonzero coefficient. For rank zero assume \(c_1=0\) and \(\operatorname{ch}_2=\chi_t\) up to scale. For nonzero rank, use the slope-normalized class \(\exp(-c_1/r)\operatorname{ch}\). This just changes the translation generators by scalar degree-one classes and multiplies the output by an invertible exponential. A \(q=1\) statement before normalization also needs control of the removed scalar slope.

The following two maps depend only on the quartic:
\[
 U_t:\Lambda^2 T\longrightarrow\Lambda^2 Q,\quad u\mapsto\iota_u\chi_t ,
 \qquad
 V_t:\operatorname{Hom}(P,Q)\longrightarrow P\otimes\Lambda^3 Q,\quad A\mapsto N_A\chi_t .
\]
The matrix of \(L^2\) on the two-form bases is twice an orthogonal matrix. After division by that map the matrix of \(\Xi\) is symmetric with spectrum
\[
 (-5)^{21},\quad (-1)^{35},\quad 3^{63},\quad 23^1 .
\]
These are multiplicities, not powers in a product. [The pencil computation](receipts/02_pencil.json) annihilates the matrix by the product of the four distinct linear factors and traces the four Lagrange projectors over the integers. For \(V_t\), use the 256 orthogonal matrices \(g_{i_1}\cdots g_{i_k}(I_8\otimes w)\) for \(0\le k\le3\) and \(w=I,X,J,H\). The full cross Gram matrices of the two outputs are diagonal. For each diagonal the squared norm is \(a+2bt+ct^2\). The triples are recorded by packet. The only identically zero packet is \(k=1,w=I\). The only additional proportional pair occurs at \(k=0,w=I\) with \(a=c=-b=1792\). This proves the ranks for all real \(t\), and hence the rational classes under discussion. Equivalently the direct sums of the complexified real output planes have the same exceptional parameter.

| \(t\) | \(\operatorname{rank}U_t\) | \(\operatorname{rank}V_t\) | Rank-zero lower bound | Nonzero-rank lower bound |
|---|---:|---:|---:|---:|
| Generic | 120 | 249 | 489 | 369 |
| \(1\) | 85 | 248 | 453 | 368 |
| \(5\) | 99 | 249 | 468 | 369 |
| \(-3\) | 57 | 249 | **426** | 369 |
| \(-23\) | 119 | 249 | 488 | 369 |

To justify the bounds, use the central words of length two. In rank zero the first possibly nonzero components of \(z_i z_j,\eta z_i,\eta\eta'\) have \(q=0,1,2\) respectively. They give \(U_t,V_t\) and multiplication of \(\chi_t\) by a two-form of \(Q\). The last map is injective. For any nonzero two-form \(b\) choose a nonzero coordinate, say \(12\). Wedge with \(b\) on two-forms supported outside \(1,2\) has rank at least \(\binom{14}{2}=91\) by looking at outputs containing both indices. Its kernel therefore has dimension at most 29. It cannot contain the image of \(U_t\), of dimension at least 57. Triangularity gives the sum of the three ranks even with unknown higher character. In nonzero rank the scalar words already give 120 dimensions at \(q=0\), and the normalized mixed words add the indicated first trace. The bivectors may overlap these blocks.

A useful sufficient condition is now literal. Suppose an actual perfect complex has rank and \(c_1\) zero, quartic \(\chi_{-3}\) up to nonzero scale, and **exactly 426** dimensions in \(\operatorname{Ext}^2\). Then its entire obstruction space injects into the full trace. The same implication holds at each rank-zero bound in the table. For the conclusion about propagation, impose in addition that the full Chern character stays Hodge along the desired family. A pure quartic suffices. If it is pure, the mixed words give exactly the stated \(q=1\) rank at equality, since the other two groups of words have zero first trace. With other Hodge components the bound still implies injectivity and the contraction identity still forces the appropriate kernel.

Here is the external deformation input used only in this conditional statement. In characteristic zero for a smooth proper family the obstruction to lifting a perfect complex through a small extension maps by semiregularity to the Hodge-filtration obstruction for its horizontal Chern character. See [Pridham, Corollaries 2.24 and 2.25](https://arxiv.org/pdf/1208.3111), and [Buchweitz and Flenner](https://arxiv.org/abs/math/9912245). For abelian schemes, the Hodge bundles and truncated de Rham cohomology are locally free and commute with base change. Degeneration identifies the last graded piece of the truncation as a subspace, so inclusion of the small ideal into the base is injective there. Thus all such images vanish for a horizontal Hodge character. Factor the thickenings at the base point into small extensions, with kernels killed by the maximal ideal. Their obstruction spaces are the original Ext group tensored with those kernels. Full injectivity gives compatible lifts by induction. For a projective family one can algebraize over the complete local base by formal existence for perfect complexes. Over the generic field this gives an algebraic Chern class after field extension. Equivalently, take a locally finite type moduli chart for the given complex or descend the finite data and use relative Hilbert schemes for the cycle. For the latter route, a cycle on the geometric generic fiber spreads on a generically finite cover of an open set. Its equality to the specified flat class holds there by comparison and parallel transport. Properness of the relative Hilbert schemes of the positive and negative parts and specialization then give all smooth fibers in the component. One may work on a smooth algebraic level cover and take a rational trace on descent. This uses neither weak semiregularity nor an assumption of uniform boundedness of unrelated infinitesimal witnesses.

## 4. Central algebra in every degree

This is an exact cohomological construction. It supplies no object of the derived category by itself. Let
\[
 R=\Lambda(T\oplus Q),\qquad
 A_\chi=R/\{u\mid u\cdot\chi=0\}
\]
with translations acting by holomorphic contraction and scalar forms by exterior multiplication. The full trace identity factors the action on the identity through this quotient. More precisely it identifies the central image modulo the kernel of the trace on it with \(A_\chi\). The degree \(k\) rank is the span of the words acting on \(\chi\). The coefficient functional in \(H^{0,16}\) defines a perfect graded pairing between degrees \(k\) and \(16-k\) on the quotient. A nonzero term of type \((p,p+k)\) can be read by contracting its \(p\) holomorphic indices and wedging the complementary scalar indices. Other holomorphic degrees do not contribute to that coefficient. This also proves that the denominator is the radical of the top pairing.

For the pure quartics at \(t=1,-3\) let \(b=8,7\) and \(s=85,57\), respectively. In degree \(k\) the scalar contribution is
\[
 a_k=\begin{cases}\binom{16}{k}&0\le k\le13,\\s&k=14,\\0&k>14.\end{cases}
\]
The two-translation contribution is \(a_{16-k}\). Indeed the images of the two contractions times one scalar span all 560 cubics in both cases. This is checked by a full-rank minor for \(t=-3\). At \(t=1\) the image contains both single-color quadratic spaces, which already suffice since every cubic repeats a color. Multiplication gives every higher exterior degree. Duality gives the scalar ranks.

Write \(m_j\) for the rank with one translation and \(j\) scalars. For \(0\le j\le7\),
\[
 m_j=16\binom{16}{j}-b\binom{16}{j-1},\qquad m_{14-j}=m_j ,
\]
with out-of-range binomials zero. Here are the details of the finite rank proof. Work on even exterior words in five letters, with two colors. Letter 0 distinguishes the Hodge halves. For each letter form the two symmetric matrices given by creation or contraction followed by the top wedge pairing with reversal of the first word. Place their entries across the colors to get two-forms \(C_i^+,C_i^-\). The invariant is \(Z_f=\sum C_i^+ C_i^-\). Indeed the reversal pairing is compatible with Clifford multiplication, and the sum contracts a hyperbolic basis with its dual, up to a constant. The lowerings are creation of letter 0 composed with creation or contraction in each remaining letter. The seven equations retain six and the difference of the last pair. The fixed polarization form is \(L_f=C_4^++C_4^-\). Thus \(4Z_f+(t-1)L_f^2\) realizes the same pencil up to basis and scale. To see the normalization, the spin group acts transitively over the complex numbers on nonisotropic polarization vectors of fixed norm. Under its stabilizer the quartic plane is two-dimensional. The distinguished quartic with eight lowerings and the polarization square fix the two axes. The relative bivector spectra, or the distinct rank drops at 1 and -3, fix their ratio.

Use the four remaining doubled weights and color for \(b=8\). Drop the last spin coordinate for \(b=7\). For each weight the certificate lists its Weyl orbit size, input size, rank of the image, rank of the known relations and number of target rows used. Signed permutations with even sign parity in four coordinates, or unrestricted signs in three, and color reversal generate these symmetries of the respective Levi groups. The matrices are built directly as \(\eta_J\wedge\iota_i\chi\). The relations multiply the \(b\) normal equations by every \((j-1)\)-scalar word. In each weight, the two ranks modulo 1009 add to the input dimension. Integral containment follows from \(N\chi=0\), so both modular lower bounds are equalities in characteristic zero. The largest reduced blocks have 1,024 and 2,208 inputs in place of 183,040. See [eight directions](receipts/08_central.json) and [seven](receipts/09_minimum.json).

The resulting Hilbert functions through degree 8 are symmetric around that degree.

| \(t\) | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | Euler |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 32 | 453 | 2912 | 11640 | 33376 | 71344 | 116064 | 144716 | 6824 |
| -3 | 1 | 32 | 426 | 2928 | 11760 | 33936 | 73164 | 120432 | 152724 | 8770 |

Riemann-Roch gives Euler characteristic zero for a complex with a pure quartic character on a sixteenfold. Its self-product has degree 8, too low to integrate. Thus neither minimal central algebra can alone be the full Ext algebra of such a complex. An explicit consistent enlargement at the level of the graded Frobenius algebra adds a space in degree 7 and its dual in degree 9 of dimension 3,412 or 4,385. Positive-degree elements of the old algebra kill both new spaces. Their mutual multiplication is evaluation times the socle with the graded sign and all other new products vanish. This is associative since all triple products involving a new pair and another positive degree vanish. It preserves the perfect pairing, corrects the Euler characteristic and leaves degrees 2 and 14 unchanged. Extend the trace by zero on the new spaces. The contraction formula still holds. This verifies compatibility of these particular constraints only. It does not construct higher products, stability data or an algebraic complex.


---

# An all-orders equation in ordinary Ext

## 1. The equation and its scope

Let \(E\) be a unitary hyperholomorphic bundle on a flat complex torus with its fixed quaternionic rotation. A direct sum is allowed. Use the marked notation of [the full trace proof](TRACE.md) and choose the rotation whose lowering is the identity \(P\to Q\). For a constant period direction \(A\), denote by \(o_A\in\operatorname{Ext}^2(E,E)\) the unscaled Atiyah obstruction, in the sign convention that it is the first curvature of the lifted Dolbeault operator. Common factors such as \(2\pi i\) can be absorbed by scaling a square root below.

**Criterion.** In the linear graph chart of the torus, the period ray \(t A\) admits a formal bundle lift starting at \(E\) after \(t=s^2\) if and only if
\[
             b\in\operatorname{Ext}^1(E,E),\qquad b^2=-o_A.                 \tag{1}
\]
If the original period convention uses a graph with the opposite sign, replace \(A\) by \(-A\). Even allowing arbitrary finite ramification gives the same necessary condition. Products in (1) are the full Yoneda products. Neither smoothness of a moduli space nor injectivity of a semiregularity map is required. The square can be nonzero, so this is different from unramified lifting over dual numbers.

For context on fixed-complex-structure formality, see [Meazzini and Onorati, Theorem 4.3](https://arxiv.org/pdf/2204.04075#page=19). The point that needs proof for the moving period is why the new differential disappears in the quotient and the new curvature survives. Here is a direct argument.

## 2. Proof by two differentials

On smooth bundle-valued forms write
\[
 D=\bar\partial_E,\qquad
 D'=\sum_i q_i\wedge\nabla_i,\qquad D_A=\sum_i A(p_i)\wedge\nabla_i .
\]
Here the holomorphic covariant derivatives use the given unitary connection. The scalar symbols are translation invariant, and constant exterior generators have derivative zero. The operator \(D+tD_A\) uses the rank-16 commuting scalar vector fields of the deformed graph, with the old antiholomorphic basis used to label their duals. This describes the formal Dolbeault complex of the varying torus. Integrability on scalar functions holds because all coefficients are constant. On bundle-valued forms
\[
 D^2=(D')^2=D_A^2=0,\quad
 \{D,D'\}=\{D',D_A\}=0,\quad
 (D+tD_A)^2=t\,O_A .
\]
Indeed the curvature has no \((2,0)\) component. The second mixed identity uses only this fact. The first mixed identity is precisely quaternionic invariance of the curvature. \(O_A=\{D,D_A\}\) is tensorial and represents \(o_A\). It commutes with both \(D\) and \(D'\).

On the graded algebra \(M\) of endomorphism-valued forms let \(d,d',d_A\) be the three induced supercommutators. The two elliptic Laplacians for \(d,d'\) agree, and \(\{d',d^*\}=0\). For a coordinate verification, put \(q=J\bar p\) in column notation with \(J^t=-J,\ J^2=-I\), so that \(\bar p=-Jq\) and \(D=\sum q_a J_{ai}\nabla_{\bar i}\). In these formulas use the induced connection on endomorphisms. Let \(K_{ij}=[\nabla_i,\nabla_{\bar j}]\). Expanding \(d d^*+d^*d\) gives the rough term \(-\sum\nabla_i\nabla_{\bar i}\) and a wedge-contraction matrix \(J K^t J^t\). For \(d'\) the rough term is \(-\sum\nabla_{\bar i}\nabla_i\) and the matrix is \(-K\). The equation \(\{D,D'\}=0\) says \(KJ^t\) is symmetric, which is \(J K^t J^t=-K\) and implies zero trace. The rough terms therefore agree as well. The mixed adjoint identity contracts commuting holomorphic derivatives against the skew matrix \(J\).

Put \(B=\ker d'\), \(I=\operatorname{im}d'\) and \(H=B/I\). The space \(B\) is a subalgebra, \(I\) is a two-sided ideal in it, and both are stable under \(d,d_A\). The complex \((I,d)\) is acyclic. Indeed a \(d\)-closed element of \(I\) is perpendicular to harmonic forms for the common Laplacian. With \(G\) its Green operator, \(d^*G\) supplies a primitive still in \(I\), by the mixed adjoint identity and commutation of \(G\) with \(d'\). By the same harmonic decomposition the inclusion of \(B\) induces an isomorphism on \(d\)-cohomology. Harmonic representatives lie in \(B\), and a \(d\)-boundary there is obtained from \(d^*G\) in \(B\). The \(d\)-action on \(H\) is zero since every \(d'\)-class has a common harmonic representative. Thus \(H\), with its ordinary quotient product, identifies with the Yoneda algebra.

For the moving term let \(R_A\) be the degree-zero exterior derivation taking \(q_i\) to \(A(p_i)\), acting trivially on coefficients. Then \(d_A=[R_A,d']\). In particular \(d_A\) induces zero on \(H\). This uses flat translation coordinates and holds without assuming that \(A\) defines a compact rotation. The image of \(O_A\) in \(H\) is \(o_A\).

Choose \(x=s\tilde b\) in \(sB^1[[s]]\) lifting \(sb\). Its curvature error
\[
 F=s^2 O_A+(d+s^2d_A)x+x^2
\]
has zero image in \(H\) by (1), when \(\tilde b\) is the harmonic representative. The error starts in order two. If its first remaining coefficient has order \(k\), the Bianchi identity \((d+s^2d_A+[x,-])F=0\) says that coefficient is \(d\)-closed. It lies in \(I\). Subtract a primitive in \(I^1\) times \(s^k\) from \(x\). This kills the coefficient and leaves the projected equation unchanged. Induction gives a flat formal lift. Conversely, squaring any lift after \(t=s^2\) first gives \(d x_1=0\), then \(o_A+[x_1]^2=0\).

For arbitrary ramification write \(t=t(s)\ne0\) with zero constant term. A formal lift can be made \(B\)-valued by successive gauge changes. If its coefficients through order \(k-1\) are in \(B\), the next coefficient has differential in \(B\), a boundary in \(M\), hence a boundary in \(B\). Choose a preimage in \(B\) and correct its class by a \(d\)-closed element of \(B\) so the difference from the given coefficient is \(d\)-exact in \(M\). An order-\(k\) gauge change removes that difference without affecting previous orders. Projecting gives \(\bar x(s)^2=-t(s)o_A\). After adjoining a square root and dividing, (1) has a solution over a field extension. The equations are finite polynomial equations over the complex numbers, so they have a complex solution. A topologically trivial smooth identification of the underlying bundles used here exists inductively because the sheaves of smooth endomorphisms are fine. The local Dolbeault lemma across nilpotent extensions identifies an integrable operator with a locally free holomorphic lift.

## 3. What would suffice for the residual family

The seven commuting lowerings of the marked spin model exponentiate to graphs, since the product of any two lower blocks on one-forms is zero. The compact dual near the Gaussian point is exactly this graph chart of dimension seven. Use \(E\) algebraic on the Gaussian fiber and with nonzero primitive second character on the marked line. If (1) is soluble for a Zariski-dense set of \(A\) **for this one bundle**, its solution image is constructible and contains an open set. This is a finite question about one multiplication tensor.

Here are the details passing from formal rays to the algebraic conclusion. Work over a smooth level base near the marked point. A formal analytic ray there gives a map from the completed local ring to \(\mathbb C[[s]]\). At every finite order the projective algebraic family and its analytic thickening agree for coherent sheaves by GAGA, and formal existence on the pullback to the complete discrete valuation ring gives the bundle. The second character equals the flat specified class over the formal ray by functoriality of Chern classes and the Gauss-Manin connection. To stay in one finite type parameter space, choose a common sufficiently positive twist at the central bundle with higher cohomology zero and globally generated. Lifting sections preserves these properties on all thickenings. A fixed Quot scheme therefore contains a point over every such ray with its specified central quotient. Restrict to the open set of bundles. If the closure of its relevant images in the base were proper near the marked point, a nonzero germ vanishing on them would have a first nonzero homogeneous term in graph coordinates. This term must vanish on the dense set of directions, a contradiction. There are finitely many components through the central point. On each the Chern class is the specified one by local constancy on the connected parameter space and invariance of the marked class. Thus one dominates. The usual spread and specialization of cycles give all smooth fibers, as in [the trace proof](TRACE.md).

This criterion does not require the central obstruction itself to vanish. Taking a different bundle of unbounded rank for every direction does not give the same implication. The [positive line construction](GAUSSIAN.md) and [symmetric reduction](SYMMETRIC.md) distinguish which parts of equation (1) have been obtained.



---

# A four-parameter family with a moving defect-one detector

The construction here fits the actual second character on the marked sixteenfold. On the same smooth fourfold it distinguishes three determinant presentations with identical rank, determinant degree, number of nodes, primitive pairing and adjoint defect. Their allowable first-order spin-period motions have dimensions 0, 2 and 4. The last presentation attains all four simultaneously. This result concerns a special four-dimensional locus through the Gaussian point. It makes no assertion of a new case of the Hodge conjecture on that locus.

## 1. Canonical degree-one classes

Use [the symmetric coordinates](SYMMETRIC.md). First work with two spatial indices. Write the abelian fourfold as \(A_x\times A_y\) with \(A=E_i^2\). For an even integral symmetric matrix \(S\) take the line \(L_S=M_S\boxtimes M_{-S}\), where \(M_S\) is the corresponding rigidified symmetric even representative on \(A\). Products, inverses and integral changes of coordinates use the canonical rigidified isomorphisms. To justify consistency, choose a symmetric representative for each integral generator before doubling. Any two symmetric representatives differ by two-torsion and have the same square up to a unique rigidified isomorphism. These isomorphisms agree under composition by uniqueness. The same convention applies in every dimension below.

Let \(v\) be an oriented primitive row and \(a\) a nonzero even integer. For \(a>0\) take the identity tensor of theta sections of degree \(a\) on the elliptic curve and their Serre duals, in that order on \(x,y\). For \(a<0\) take first the degree-one cohomology of the negative line and then the dual sections of the positive line. Duality here evaluates the ordered cup product in a fixed generator of \(H^1(\mathcal O)\). Pull back by the row \(v\) on both factors. Call this degree-one class \(K(a,v)\) of \(L_{aP_v}\). The normalization of the two volume generators can be chosen to give \(F(P_v)\) in the product. With multiplication in displayed order the rules are
\[
 \begin{split}
 K(a,v)K(-a,v)&=-a F(P_v),\\
 K(a,v)K(b,w)&=\det(v,w)\,\Pi_{v,w}\quad (\det(v,w)\ne0).
 \end{split}                                                       \tag{1}
\]
In the second formula the target for the matrix \(T=aP_v+bP_w\) is identified with the endomorphisms of the unique nonzero cohomology of \(M_T\) by Serre duality and the coordinate volume on \(A\). The symbol \(\Pi_{v,w}\) is an idempotent there. It is the identity for a unimodular pair. For other pairs it is the projector onto the cohomology pulled back from the surface with the two indicated rows, using the corresponding trace projection.

Here is the sign and isogeny check. For opposite rows the theta evaluation on each factor is the Kronecker pairing. With positive degree first, one odd entry crosses the odd entry of the next tensor. The trace is thus minus the dimension \(a\). Reversal changes the sign. For independent rows take the product in that row order before pullback. The sign moving the second \(x\)-entry past the first \(y\)-entry equals the sign needed for the ordered tensor product of dual bases. They cancel. Thus the product before pullback corresponds to the identity. On pullback the top coherent volume multiplies by \(\det(v,w)\), including its sign. The image and its dual pair perfectly with this factor. The orthogonal complement for the duality is the complement to the trace summand, since averaging over the finite kernel splits that summand. This proves (1). The projection for a fixed \(T\) is unchanged under a signed permutation of the rows and the corresponding permutation of degrees. In particular one may not simply declare a nonunimodular product equal to the identity.

## 2. Six lines and their mixed products

Write the two-by-two diagonal sign matrix as \(H\), and let \(A=xX+zH\) be a traceless symmetric matrix. Index six vertices by
\[
                   P=I,\quad M=-I,\quad S=H,-H,X,-X .
\]
The line at a vertex \(T\) is \(L_{lT}\), for an even positive \(l\). For the four intermediate vertices choose respectively
\[
 n_S=(0,1),(1,0),(1,-1),(1,1),\qquad
 m_S=J n_S,\quad k_S=2l/(n_S^t n_S),\quad t_S=\mathrm{tr}(AS)/2 .
\]
Vectors are transposed as necessary for the row map. Then \(k_S P_{n_S}=l(I-S)\) and \(k_S P_{m_S}=l(I+S)\). Define a degree-one matrix by its only nonzero entries.

| Arrow | Entry |
|---|---|
| \(P\to S\) | \(K(-k_S,n_S)\) |
| \(M\to S\) | \(K(k_S,m_S)\) |
| \(S\to P\) | \(t_S K(k_S,n_S)\) |
| \(S\to M\) | \(-t_S K(-k_S,m_S)\) |

Let \(b_0\) be the first two rows of arrows, \(b_A\) the last two. Each squares to zero. By (1) the diagonal of \((b_0+b_A)^2\) at \(S\) is \(2lt_S F(I)\). At \(P,M\) it is \(2lF(A),-2lF(A)\) because \(\sum_S t_S S=2A\). These entries are \(lF(AT+TA)\) at all six vertices, exactly minus the curvature in the [chosen convention](CURVED.md).

For distinct intermediate vertices \(S,T\), the paths from \(S\) to \(T\) have coefficients \(t_S,-t_S\). The row determinants agree since \(\det J=1\). For one \(X\)-type and one \(H\)-type vertex the two row pairs are unimodular. For opposite vertices the two row pairs are signed permutations of each other. This includes the index-two plane of the two \(X\)-type rows. The projections therefore agree and the products cancel. From \(P\) to \(M\) the paths for \(S,-S\) also have opposite coefficients, equal row determinants and the same projector, by the same signed permutation. The reverse direction is identical with both row orders switched. There are no other mixed paths. Thus
\[
                     b_0 b_A+b_A b_0=-o_A.                          \tag{2}
\]
This is a polynomial identity in two independent parameters. [The product test](receipts/20_fourplane.json) covers both projection types and 48 choices of scale and parameters. Reversing both arrows of one edge by a common minus sign preserves its diagonal products and spoils mixed cancellation. The negative control tests the missing condition of the diagonal-only construction.

## 3. A fixed nonsplit extension instead of a quadratic base change

The split bundle solves the ramified equation. One can do better with the same six lines. Take the ordinary extension of the two outer lines by the four intermediate ones given by \(b_0\). All eight indicated classes are nonzero, so this extension class is nonzero. It has a simultaneous unramified lift in the two active directions. Directions where all line curvatures vanish may be added independently.

For precision introduce formal parameters \(u,v_1,v_2\) and parameters \(w\) for the automatic directions. Use period \(u(v_1 X+v_2 H)\) in the two active directions and \(w\) in the others. In the quotient algebra of [the all-orders proof](CURVED.md) use \(u b_0+b_{v_1 X+v_2 H}\). Equation (2) cancels the projected curvature. The recursive correction works in the ideal of all parameters by total degree, using harmonic representatives and the primitive \(d^*G\). Give the outer bundles weight 0 and the intermediate ones weight 1. In the entry from weight \(j\) to weight \(i\) every monomial \(u^p v^\beta w^\gamma\) has
\[
                          p-|\beta|=i-j .                           \tag{3}
\]
The initial terms have this property. The period terms have difference zero, multiplication adds the differences and the primitive preserves all blocks. This proves (3) by induction.

Conjugate by \(u^{-i}\) on weight \(i\). The monomial now has power \(|\beta|\) of \(u\), so it is a monomial in \(uv_1,uv_2,w\). Each entry has only finitely many terms at each new total degree by (3). The constant term is precisely the chosen representative of \(b_0\), since only the order-one weight increase can become constant. The resulting operator describes the ordinary central extension and a formal lift in independent unramified period coordinates. On the original extension, vanishing of the obstruction therefore holds on **all** trace inputs by the full contraction identity. This argument does not require the extension to have a hyperholomorphic connection.

## 4. Assemble the actual quartic and determine its motion

Use the two active matrices \(C_1=X\otimes I_4\) and \(C_2=H\otimes I_4\) of the eight-coordinate model, along with the two automatic lowerings. For the eight four-vectors \(v=(1,\pm1,\pm1,\pm1)\) put \(k_v=1\). For the four coordinate vectors put \(k_v=4\). For each such \(v\), pull the six-line construction back by the row \(v\) on each of the two four-coordinate groups, on both elliptic factors. These are split surjections because \(v\) is primitive. The six matrices in unscaled units are \(k_v T\otimes P_v\). Use the common even factor two, thus \(l=2k_v\). Pullback of the product calculation agrees with the ambient obstruction since
\[
                 \{C_j,T\otimes P_v\}=\{A_j,T\}\otimes P_v
                 \qquad (A_1=X,\ A_2=H).
\]
Here braces denote the sum of the two matrix products. These 12 extensions account for 72 ranks. For each of the six symmetric Pauli words \(M_j\) beginning with J include \(a_j\) copies of each of the two unscaled matrices \(\pm 2M_j\). They contribute 24 further line summands. Their obstructions are zero on the indicated four-plane.

Let \(E_{\rm split}\) denote the 96-line sum and \(E_{\rm ext}\) the bundle with the 12 indicated extensions. Both have
\[
           \operatorname{ch}_1=\operatorname{ch}_3=0,\qquad
           \operatorname{ch}_2=32Z .
\]
For a direct check, the unscaled outer-product sum over all 96 matrices is \(8\sum a_j M_j\otimes M_j\). On the first-letter \(I,X,H\) parts use the fourth moment of the 12 four-vectors with weights \(k_v^2\), as in [the preceding ray design](SYMMETRIC.md). On the J part the formula follows from the paired multiplicities. Apply the covariance identity there, multiply by \(2^2/2!\), and use additivity for the extensions. This computes the claimed character.

For the split bundle the seven first-order obstruction columns vanish exactly on the first two directions. In the other five directions their Gram matrix is \(24576 I_5\) in the scalar entry coordinates of the marked chart. Even in the nonsplit presentation the last 24 lines still split off. On those lines the last three directions have Gram \(6144 I_3\) and the first four are zero. Thus the nonsplit bundle has exactly four unobstructed first-order period directions. The other three also fail the full first-trace test. On an offending summand choose its projector times a scalar two-form whose product with the nonzero obstruction is nonzero. Such a form exists by completing a nonzero two-form coordinate. This supplies a trace outside the required kernel. The first nonzero fourth-character fault found by the script uses exterior indices \(0,1,2,21,28,29,30,31\), with coefficient \(-384\) in the unscaled real convention after removing the common phase. The entire character is not horizontal on all seven parameters.

## 5. Matched determinants on the same fourfold

Take a common \(X\) cut by twelve divisors in \(|t\theta|\), for example \(t=18\), and twist by \(a\theta\), \(a=12t+24\). Besides the two bundles above take the [first 96-line construction](DETERMINANT.md) with its line classes multiplied by four. For an explicit realization in the same chart use Hermitian matrices \(iR\) with
\[
  R=I\otimes W,\ W=IIJ,IJX,IJZ,\qquad R=g_j,\qquad R=g_i g_j\ (i<j)
\]
in the three types with the old multiplicities \(2,3,1\). They have the same Clifford and commutation identities. The [matched determinant receipt](receipts/21_detector.json) verifies their second character before scaling and the normal Gram after scaling. The latter is \(24576 I_7\).

In these three cases use the determinant of 96 general sections of the restricted twisted bundle. The following checks make [the determinant lifting proof](DETERMINANT.md) applicable.

* The largest line matrix norm is 8. All differences on the abelian variety have norm at most 16. Subtracting any positive multiple of \(t\theta\) from such differences makes them negative definite. Koszul restriction therefore leaves their \(H^1\) unchanged. The chosen twist gives the needed vanishings by \(a-8>12t=K_X/\theta\), duality and the line filtration. For the tested \(t\) the summands are very ample by \(a\theta+h=2((a/4)\theta-h)+3((a/6)\theta+h)\). The extensions are globally generated by the first-cohomology vanishing on the subbundles.
* For the split bundles the kernel-line incidence is a smooth complete intersection with one extra divisor generator. The extension is obtained by multiplying the 12 extension classes by a common parameter. Every nonzero scaling is isomorphic. General sections at zero lift by the same vanishing. Transversality and smoothness of the kernel incidence persist on an open set. Its second Betti number is locally constant there. Thus the one extra generator persists, with its nonzero intersection on the exceptional curves. Equivalently the defect is at most one by evaluation semicontinuity and at least one by the primitive pairing. This gives defect one also for general sections of the extension.
* For the 24 remaining lines, each difference between distinct types or with an active line has symmetric-matrix rank at least four. The [rank counts](receipts/21_detector.json) are 36 differences of rank at least four in the first group and 900 of full rank, counting distinct ordered matrix differences by value. In fact two different Pauli directions commute or anticommute, and a neutral matrix is invertible while an active one has rank two. Hence the cross \(H^1\)'s vanish by the line index calculation, also after restriction and passage to the extension by the long exact sequence. The block projectors separating these types lift over every infinitesimal deformation. The same argument for the first control separates its 31 paired types. The block determinant classes are therefore necessary Hodge classes along any such deformation.

The determinant line has degree \(96a\) in units of \(\theta\). The incidence divisor pushes to
\[
                  \binom{96}{2}a^2\theta^2-32Z ,
\]
with primitive component \(-32P_0/5\). In the node formula of the determinant note replace 3 by \(t\) in the cut factor and \(Z\) by \(16Z\) in the Porteous expansion. At \(t=18\) the common node count is \(568317705923148801247766965482167556951244800\) and the primitive pairing is \(-571962445101481343558300467200\). These numbers come from intersection theory for general sections. All three adjoint evaluations gain one rank on appending the prescribed jet column.

The lifting proof for the determinant applies at every order. On each allowed bundle lift the determinant can be kept fixed: if a lift changes it by a topologically trivial line, twist by the inverse 96th root of the change, using the formal Picard group. The complete intersection itself lifts by lifting its ample equations. Conversely an equisingular lift forces a lift of the bundle. The first-order period dimensions are therefore **0, 2 and 4**, respectively. The middle case gains the two further directions after quadratic ramification, by (2). For both new bundles the last three directions cannot enter even after ramification. The neutral block determinants impose their exact linear Hodge equations in the graph chart: the \((0,2)\) evaluation of a mixed line class on a graph is linear in the graph map, with no quadratic term. For the old bundle these equations cut out the origin. By full support of the unique node relation, preserving an adjoint defect locally requires preserving every node. These are local statements at the specified determinants. Systems with several independent defects or different central presentations are outside this comparison.



---

# A simple bundle with the full first trace inside the spin kernel

## 1. Result

On the marked Gaussian member of the actual spin family there is a simple ordinary vector bundle \(K\) with the following properties.

* Its full rational Chern character is horizontal of Hodge type in the seven spin parameters. Its second character has nonzero component along the primitive quartic. Its first character is polar.
* On **every** element of \(\operatorname{Ext}^2(K,K)\), the \(q=1\) trace lands in the specified 543-dimensional kernel. Its image has dimension **368**. A torsion-free precursor \(E\) of slope zero has image dimension **248** and normalized second character \(128 Z\).
* If \(o_1,\ldots,o_7\) are the seven central obstruction classes, their subalgebra on either object is
\[
                \mathbb C[t_1,\ldots,t_7]/(t_1,\ldots,t_7)^6,\qquad t_i\mapsto o_i .
\]
In particular \(o_A^7=0\), indeed \(o_A^6=0\), while \(o_A^5\ne0\) for every nonzero complex direction \(A\). The rank string by powers is \(1,7,28,84,210,462,0\).

These are large objects. The construction does not have small total \(\operatorname{Ext}^2\). It gives an example passing the full first-slice and seventh-power requirements with a surviving obstruction. Neither of these requirements, even together with horizontality of the entire character, implies propagation. This concerns the degree-two input to the first trace. The dual degree-14 input naturally sees the obstruction.

The argument uses [the full contraction identity](TRACE.md) and the **linear** part of [the symmetric calculation](SYMMETRIC.md), Sections 3 to 6. It does not assume a solution of its mixed-product equations.

## 2. A collection of lines and incidence weights

Use \(B=E_i^{16}\) and the real symmetric marking. For one copy of the ball in Section 5 of the symmetric calculation use precisely the positive multiplicities \(m_S\) there, before enlarging its line scale to supply matrix channels. Use \(L_{8S}\) instead, that is, the line of Hermitian matrix \(8H\otimes S\), with \(H=\operatorname{diag}(1,-1)\). Its normalized sum character is \(\exp(128Z)\). Write \(h_i\) for individual first characters and \(o_i(A)=N_A h_i\). Here a subscript \(i\) on a line indexes a copy, distinct from a period index in the result above.

For each edge of the lattice \(T-S=P_v\), join each copy at \(S\) to each copy at \(T\). Let \(W_e\subset Q\) be the two-dimensional space of scalar forms from the two copies of the row \(v\) on the elliptic factors. Then \(h_j-h_i\) has its scalar factors in \(W_e\), and \(F(P_v)\) generates \(\Lambda^2 W_e\). For every spin direction \(A\) there are signed weights \(b_e\in\Lambda^2 W_e\) with
\[
                     o_i(A)=\sum_{e\ {\rm at}\ i}\varepsilon_{ie} b_e ,
                     \quad \varepsilon_{ie}=-\varepsilon_{je}.
                                                               \tag{1}
\]
This is exactly (2) of the symmetric calculation and its finite version, applied to the derivative of the sum character. Divide an aggregated edge weight by \(m_S m_T\) to distribute it over all pairs. The two automatic directions have weight zero. The eighth direction \(I\) kills all the summands.

Use 21 such graphs to test the whole normal algebra. Choose each unordered pair of inactive coordinate directions once. The corresponding chart is obtained by exchanging the old inactive indices with the new ones. A disjoint exchange of \(i,j\) uses the matrix \((I+g_i g_j)/\sqrt 2\), acting on both Hodge halves. Conjugation sends \(g_i\) to \(g_j\), \(g_j\) to \(-g_i\) and fixes the rest. The matrix is unitary and symplectic. It preserves \(L,Z\) and the eighth direction. For the product \(U\) of at most two such exchanges, \(U=W/\sqrt d\) with Gaussian integral \(W\), \(d=1,2,4\). The transformed Hermitian matrices \(8U(H\otimes S)U^*\) are even integral. Thus the transformed classes are still actual line classes on the *same* torus. The transformed rank-two difference has a rational Gaussian two-plane of scalar factors, since a common square root does not affect its span. The transformed (1) follows by equivariance. Let \(F_*\) be the direct sum over all vertices with their copies in all charts. It has rank \(21r\), with \(r\) the explicit [875-digit integer](receipts/18_balance.json). Its normalized character is still \(\exp(128Z)\).

Every graph on its types is connected. The inward argument of Section 4 of the symmetric calculation gives a path to the box. Inside it the basis steps reduce the coordinates to zero. Each individual copy has an incident edge. All charts share the trivial line as a type. To make the labeled graph connected, also join copies of this trivial vertex from different charts by auxiliary edges of weight zero. These extra links will be specified separately to avoid identifying equal-type diagonal entries by an invalid argument.

## 3. Bind the restrictions on the full Ext group

First use all ordinary edges, whose endpoints have different classes. The ratio of the two endpoint lines pulls back from a nondegenerate line on an abelian surface quotient. Here is a direct justification. Its Hermitian matrix has rank two, trace zero and a Gaussian rational kernel. Over the Gaussian integers the saturated kernel is a direct summand of the lattice, since that ring is a principal ideal domain. Choose a Gaussian unimodular basis adapted to it. The matrix then has a nondegenerate two-by-two block and a zero block. The even representatives ensure actual pullback. The surface block has index one. Denote the connected kernel by \(D_e\simeq E_i^{14}\). Its space of scalar one-forms is \(Q/W_e\).

In translates of \(D_e\) take all coordinate abelian fourfolds from a fixed product splitting of \(D_e\), each translated independently in \(B\). For each \(j\le4\) the simultaneous restrictions of \(H^j(\mathcal O_{D_e})\) to these fourfolds are injective. Each exterior coordinate occurs in one of the four-coordinate subsets. The difference line restricts trivially on each translate of \(D_e\), and is trivial on a neighborhood of that fiber by local triviality downstairs. For each selected fourfold \(Y\) use the quotient
\[
              L_i\oplus L_j\longrightarrow i_{Y*}(L_i|_Y)
\]
given by the two restrictions with coefficients 1 and 1 in a chosen local identification. Set the map to zero on every other summand. For the auxiliary zero-weight edges joining trivial lines take any translated coordinate fourfold and the same sum of restrictions. All chosen fourfolds, including any later additions, can be made disjoint. They are a finite list and the difference of two fourfolds has dimension at most eight in the sixteenfold.

Let \(G\) be the direct sum of these quotients and the corrections in Section 5. Put
\[
                    0\longrightarrow E\longrightarrow F_*
                           \xrightarrow{\pi}G\longrightarrow0.        \tag{2}
\]
Each component map is surjective, hence so is \(\pi\). The support has codimension 12. By the local Koszul resolution \(\operatorname{Ext}^j(G,F_*)=0\) for \(j<12\). For \(x\in\operatorname{Ext}^j(E,E)\), \(j=0,2,4\), its composite into \(F_*[j]\) therefore has a unique extension \(x_F:F_*\to F_*[j]\). Complete the square to a map of triangles. It gives \(x_G:G\to G[j]\) with \(x_G\pi=\pi[j]x_F\). Signs on the last map of the shifted triangle do not affect this square. The disjoint components of \(G\) have no cross Ext groups.

Write \(x_i\in H^j(\mathcal O_B)\) for a diagonal entry of \(x_F\). At an ordinary link, evaluate the square on its two inputs and project to its quotient. The restrictions of the two cross entries between those inputs vanish. Indeed their groups are the cohomology of the index-one surface line times scalar cohomology of the kernel. They have positive cohomological degree on the surface and restrict to zero on the fiber by the product formula. The two composites with \(x_G\) agree after local identification of the input lines. This is an equality in \(H^j(\mathcal O_Y)\), because precomposition from a locally free line to this supported sheaf is computed on \(Y\) and can be checked in the indicated neighborhood. It follows that \(x_i|_Y=x_j|_Y\) for all the chosen fourfolds on this edge. Consequently for \(j=2,4\),
\[
                  x_i-x_j\ \in\ W_e\wedge\Lambda^{j-1}Q ,
       \qquad b_e\wedge(x_i-x_j)=0 .                                 \tag{3}
\]
The argument applies to arbitrary Ext inputs. No splitting of the entire Ext algebra has been assumed.

For simplicity take \(j=0\). Different types have no Hom, since a nontrivial zero-slope line admits no section. On each ordinary link \(x_G\) is scalar on that quotient. The functional on an input multiplicity space is just its chosen coordinate. The compatibility square forces that row of the endomorphism of the multiplicity space to be the scalar times the coordinate row. It forces the same scalar on the row at the other endpoint. This argument applies in the **whole** multiplicity space of that type, even if the same line occurs in several charts. Every copy has an ordinary edge. Thus the endomorphism is diagonal and constant on every connected component of the ordinary graph. The auxiliary sums of two coordinates on trivial lines now identify these constants. An endomorphism of \(E\) mapping to zero on \(F_*\) is zero by the inclusion in (2). This proves simplicity.


## 4. First trace and exact nilpotence order

In cohomological degrees below 12, restriction of a locally free sheaf's cohomology to the complement of the supports is injective by local cohomology and depth. Use algebraic coherent cohomology for this step. On that complement \(E=F_*\), and the morphisms there agree. By functorial restriction of the Atiyah class, for \(j=2,4\) and \(q+j<12\),
\[
                    \sigma_q(x)=\sum_i h_i^q x_i/q!.
\]
Thus for \(q\ge1\) the lowering \(N_A\sigma_q(x)\) vanishes. To see this substitute (1). On an edge the two contributions differ by \(b_e\) times
\(h_i^{q-1}x_i-h_j^{q-1}x_j\). This vanishes by (3) and \(b_e\wedge(h_i-h_j)=0\). The eighth lowering is already zero on all lines. On degree two this gives **upper rank 248** for \(q=1\) by [the joint kernel calculation](TWISTOR.md). Central mixed words differentiate \(\operatorname{ch}_2(E)=128\,\operatorname{rank}(E)Z\), giving the matching lower rank. The zeroth trace is onto since the rank is nonzero. In fact the two traces have joint image \(\Lambda^2Q\oplus K_8\). The scalar words have zero first trace since \(c_1=0\), and the mixed words have zero zeroth trace.

For \(x\in\operatorname{Ext}^4(E,E)\) use \(q=6\), where \(6+4<12\). By [full contraction](TRACE.md),
\[
               \operatorname{tr}(o_A^6 x)=N_A^6\sigma_6(x)=0.
\]
Serre duality gives \(o_A^6=0\). Polarization works since the obstruction classes are even and central. All degree-six monomials in them vanish.

For the converse through degree five, restriction to the open complement detects each diagonal line product in \(H^{2k}(\mathcal O_B)\), since \(2k<12\). Fix one chart with its five active variables \(a_j\). On the vertices \(S=\sum b_j C_j\) the obstruction is, up to a common nonzero scalar and the change of basis, \(\sum a_j b_j F(I_8)\). This follows from the Clifford anticommutators. All vectors of integers with absolute sum at most five occur in the ball. The form \(F(I_8)^k\) is nonzero through degree eight. A homogeneous relation of degree \(k\le5\) would therefore vanish on the integer points \(b\) of the degree-\(k\) simplex in the five active coordinates, with all inactive variables set to zero. Such evaluation is injective. For instance on the hyperplane \(\sum b_j=k\), the polynomials \(\prod_j\binom{b_j}{m_j}\) with \(\sum m_j=k\) are the cardinal basis there, and homogenization identifies that polynomial space with homogeneous degree \(k\). Signed coordinate changes can be absorbed in the \(b_j\). Every monomial of degree through five uses at most five variables and hence occurs on at least one of the 21 charts. So there is no relation. This proves the exact algebra. [The link checks](receipts/22_links.json) verify the exterior identities and the depth windows. [The rotation and interpolation checks](receipts/23_bundle.json) verify all charts and the power ranks.

## 5. Making the entire character horizontal

Restricted low traces are unaffected by any additional quotient supported on disjoint smooth fourfolds. The purpose of this freedom is to control the top five Chern components in (2). The correction has a finite positive realization.

For \(s=12,\ldots,16\), let \(H_s\) be the rational classes of type \((s,s)\) on the Gaussian torus. The classes of translates of Gaussian coordinate subgroups of dimension four and of their Gaussian linear changes of coordinates span \(H_{12}\) over the rationals. Here is a concrete proof. In the standard complex coframe such a subgroup class, up to a positive rational factor and the fixed exterior convention, is the Hermitian tensor \(w\bar w^t\) of a decomposable twelve-vector. Any rational Gaussian twelve-plane defines a subgroup by taking the connected kernel of integral Gaussian equations after clearing denominators. Diagonal matrix units come from coordinate planes. For two twelve-subsets \(I,J\), pair their unmatched indices arbitrarily. Wedge their common indices with the vectors \(e_i+z_i e_{j(i)}\) for \(i\in I\setminus J\), taking \(z_i\in\{1,-1,i,-i\}\). In \(w\bar w^t\), finite Fourier projection to the character using every phase with exponent one isolates the entry with all replacements on the first side and none on the second. Its conjugate gives the reverse entry. The two real Hermitian combinations span the two real coordinates. These are actual rational cohomology classes up to the constant convention. Equivalently the real span is the whole real \((12,12)\) space and the generators are rational, which proves the rational assertion by linear independence.

Hard Lefschetz on the torus implies \(\theta^{s-12}H_{12}=H_s\) for these \(s\). For example every Lefschetz string reaching degree \(2s\) in these high degrees already passed through degree 24, and the decomposition is rational and respects type. Choose a finite spanning set of the indicated subgroups \(Y\). Allow the five integers \(a=3,4,5,6,7\). The character vectors
\[
                  [Y]e^{a\theta}=\operatorname{ch}(i_{Y*}\mathcal O_Y(a\theta))
\]
span the direct sum of the five \(H_s\). The equality follows from Riemann-Roch and trivial tangent bundles. The spanning statement follows from the five-by-five Vandermonde matrix and the preceding surjections. The same formula with the restricted first character in place of \(a\theta\) holds for each ordinary link quotient.

For a fixed \(Y\) the orbit sum over coordinate phases and permutations preserving the product polarization is a positive multiple of \(\theta^{12}\): the phases remove off-diagonal entries, and the permutations equalize diagonal entries. Its twist sum for fixed \(a\) is therefore horizontal. Express the negative of the total link character in the rational span above. Replace all negative coefficients by adding sufficient multiples of these orbit sums, one generator at a time. The sum of link and correction characters is now polar. Clear denominators by repeating *all* prescribed link and correction quotients on new, disjoint translates. This changes neither the input rank nor any required link equation.

Each extra quotient is available from the trivial-line summands of \(F_*\). The restrictions of \(\mathcal O_B(a\theta)\) are globally generated for these \(a\). Five general sections have no common zero on a fourfold by the dimension of the incidence, so five trivial summands suffice. There are more than five of them. They can be used repeatedly because all supports are disjoint. The original link rows still force simplicity. Consequently the full character of \(E\) is the difference of \(21r\exp(128Z)\) and a polar class supported in degrees at least 24. Its full character remains Hodge along the seven parameters. No such assertion is needed about the individual quotient sheaves.

## 6. Passage to a simple vector bundle

Take \(E_0=E\). For \(j=0,\ldots,10\) choose a sufficiently large \(n_j>0\) so \(D=E_j(n_j\theta)\) is generated by sections, has no higher cohomology and has strictly more sections than its rank. Set
\[
       E_{j+1}=\ker\left(P=H^0(D)\otimes\mathcal O_B
                            \xrightarrow{\rm ev}D\right).
\]
Serre vanishing and the Hilbert polynomial suffice at each of these finitely many steps. The kernel in (2) has local projective dimension 11 along the supports by the Koszul resolution, since the quotient is locally a line on a regular immersion of codimension 12. Each evaluation drops positive projective dimension by one. Thus \(K=E_{11}\) is locally free.

Here are the Ext and trace details. On the two-term presentation \([P\to D]\), represented with locally free resolutions, the endomorphism complex filtered by internal block shift has columns from \(\operatorname{Ext}(D,P)\), the two diagonal groups, and \(\operatorname{Ext}(P,D)\), in shifts \(-1,0,1\). The first vanishes in degrees below 16 by Serre duality, the last in degrees above zero by construction. In degree zero the map \(\operatorname{End}(P)\to\operatorname{Hom}(P,D)\) is an isomorphism by full evaluation. This gives
\[
 \operatorname{End}(E_{j+1})\simeq\operatorname{End}(D),\qquad
 \operatorname{Ext}^k(E_{j+1},E_{j+1})
 \simeq\operatorname{Ext}^k(P,P)\oplus\operatorname{Ext}^k(D,D),
                    \quad 1\le k\le14 .
\]
Indeed a cocycle in that range can be made triangular by removing its closed shift \(-1\) block by a boundary. Its diagonal classes are unambiguous by vanishing one degree lower as well. Any pair in positive degree lifts by solving the shift-one equation. A remaining isolated shift-one block is exact by vanishing or by the degree-zero surjection just described. This also proves multiplicativity in the indicated range and simplicity by induction.

Take block-preserving connections in the cone. The Atiyah representative is triangular with the two ordinary Atiyah representatives on its diagonal. Its supertrace on a triangular input is the difference of the two traces, including the shift of \(D\). The obstruction projects to zero on \(P\) and to the old obstruction on \(D\), since the polar twist deforms. In particular all products through degree six in the obstructions have exactly the asserted vanishing or nonvanishing, as their Ext degrees are at most 12.

Under each twist the pair of trace components changes from \((x,y)\) to \((x,y+n_j\theta\wedge x)\) by the scalar connection rule. Each evaluation then sends \((x,y)\) and arbitrary scalar trace \(z\) on \(P\) to \((z-x,-y-n_j\theta\wedge x)\). From the joint image in Section 4, after the first step and thereafter it is
\[
              \Lambda^2 Q\ \oplus\ (K_8+\theta\wedge\Lambda^2Q).
\]
The summands of the second factor meet trivially since \(N_I\theta\) is a nonzero multiple of the symplectic form on \(Q\), and wedge by that form is injective on scalar two-forms. Both summands are killed by the seven normal equations. This proves the first-trace rank \(248+120=368\). The Chern character remains horizontal by additivity and polar twists. The primitive part of its second component changes sign at each evaluation and survives. The construction gives no stability assertion for \(K\). In particular, the extra endomorphism-matrix summands make the total \(\operatorname{Ext}^2\) large even though the trace image is small.



---

# A five-dimensional period slice from subtori and their annihilators

## Result

On the Gaussian member of the specified spin domain there is an ordinary filtered vector bundle of rank 2,700 with first and third Chern characters zero and second character \(512 Z\). It lifts formally, without ramification, on five independent period coordinates (`[T2]` finite-certificate + Dolbeault lifting proof, verified standalone by `challenges/track6_nl_divisor_and_sparse_s9_sp8/verify_spin27_fiveplane_subtorus_bundle.py`). A transverse determinant on the smooth complete-intersection fourfold moves with it. The two residual coordinates have independent obstructions on both this bundle and its determinant. This is a construction on a special locus. It does not give the general seven-dimensional statement.

There are three ingredients. First replace the two-dimensional row calculation of the four-plane construction above by inclusions of lattice subspaces in dimension four. Products now have an orientation rule in the lattice. Second, transform the resulting sheaves to projectively flat bundles. The degrees of the transform give exactly the unequal multiplicities required by the curvature. Third, factor the coefficient matrices with a weight difference of one along every arrow. This removes a quadratic base change. The largest coefficient matrix needed for the polynomial identities has size 50.

We use the second spin chart. Its five active symmetric matrices are \(C_1,\ldots,C_5\). The first three are \(c_i\otimes I_2\), where in the two-letter notation
\[
                c_1=XI,\qquad c_2=ZI,\qquad c_3=JJ.
\]
Here \(Z\) in a matrix word means the diagonal sign matrix, and \(Z\) as a cohomology class means \(\Xi+L^2\). Put \(J_*=IJ\). The directions realized below are the two automatic lowerings and the first three active lowerings. All cohomology for the arrow calculations is coherent cohomology over the complex numbers.

## 1. The subspaces and their incidences

Let \(V=\mathbb R^4\) and \(\Lambda=D_4\), the integer vectors with even sum. Call the lines generated by permutations and sign changes of \((1,1,0,0)\) long. Call the coordinate lines and the lines through \((1,\pm1,\pm1,\pm1)/2\) short. Use these 48 subspaces \(U\).

| Dimension | Subspaces | Count | Gram determinant \(d_U\) of \(\Lambda\cap U\) | Copies before transform |
|---|---|---:|---:|---:|
| 4 | All of \(V\) | 1 | 4 | 2 |
| 3 | Orthogonal complements of short lines | 12 | 4 | 1 |
| 2 | Spans of two nonorthogonal distinct long lines | 16 | 3 | 1 |
| 2 | \(J_*\)-complex lines through long lines | 6 | 4 | 1 |
| 1 | Long lines | 12 | 2 | 1 |
| 0 | Zero | 1 | 1 | 2 |

The determinant of the zero lattice is one. Write \(P_U\) for orthogonal projection and \(T_U=2P_U-I\). Join \(U\subset W\) when the dimensions differ by one. The lattice certificate (`challenges/track6_nl_divisor_and_sparse_s9_sp8/fiveplane_receipts/25_lattice.json`) records \(12T_U\), bases of all 48 lattices, the 144 edges and the linear weights used below. It is enough to take bases from the long roots in \(U\). The gcd of maximal minors in a \(D_4\) basis is one in each case.

The search began with all symmetric elements of the reflection group on these 24 rays. For a curvature coefficient \(c_i\) the necessary diagonal equation at \(T\) puts \(c_iT+Tc_i\) in the span of the incident rank-one differences. Removing vertices that fail for some \(i\), and then testing with the remaining incidences, gives \(140,68,20,0\). Allowing rational planes through pairs of the 24 rays gives \(172,100,100\). The table selects a smaller closed list admitting all the products below. The number 100 is only the size after this particular pruning test.

## 2. Arrows of degree one with a common sign rule

Use the complex torus \(A=V_{\mathbb C}/\Lambda[i]\) with dual \(\widehat A=V_{\mathbb C}/\Lambda^*[i]\) in the product-elliptic identification. A rational subspace gives a connected subtorus \(A_U\). Its annihilator is the corresponding subtorus \(\widehat A_{U^\perp}\). Work on \(A\times\widehat A\) with
\[
                 E_U=\mathcal O_{A_U}\boxtimes
                       \mathcal O_{\widehat A_{U^\perp}} .
\]
Include the copies in the last column of the table. For each \(U\subset W\) on an edge choose a primitive generator of \(\Lambda_W/\Lambda_U\), using its orthogonal lift \(v\) to \(W\cap U^\perp\). Orient each subspace lattice once, requiring a positive basis of \(\Lambda_U\) followed by the chosen generator to orient \(\Lambda_W\). Put
\[
             r=v^tv=d_W/d_U,\qquad w=v/r,\qquad
             P_e=vv^t/r=P_W-P_U .
\]
The first identity follows from Gram determinants. The vector \(w\) is the orthogonal representative of the dual quotient generator for the reversed inclusion of annihilators. The perfect pairing of the lattice quotients follows from extending a primitive lattice flag to a basis.

For an inclusion \(D\subset H\) of these consecutive subtori, let \(R\) denote ordinary restriction of structure sheaves and \(G\) the degree-one arrow in the reverse direction. It is the boundary of
\[
            0\longrightarrow\mathcal O_H\longrightarrow
             \mathcal O_H(D)\longrightarrow N_{D/H}\longrightarrow0,
\]
using the primitive normal section to identify the right-hand term with \(\mathcal O_D\). Push this sequence into the ambient variety. Use \(G_x\boxtimes R_y\) for the upward arrow from \(E_U\) to \(E_W\) and \(R_x\boxtimes G_y\) for the downward one. Each arrow has a multiplicity matrix. The \(x,y\) subscripts specify the two abelian factors.

For two rational subspaces \(U,U'\), the relative codimension of intersection of the two product supports in either of them is \(\dim U+\dim U'-2\dim(U\cap U')\). On a length-two path with distinct endpoints this equals two. Local linear coordinates on the universal cover and the Koszul resolution show that sheaf Ext below that degree vanishes. In degree two the sheaf Ext is a line on each component of the intersection. Concretely its fiber is the determinant of the two target tangent directions modulo the source. Consequently the global degree-two class is determined by these local values, by the local-to-global spectral sequence.

For equal-dimensional endpoints with two paths, the intermediate spaces are their meet \(M\) and join \(H\). The integral sum \(\Lambda_U+\Lambda_{U'}\) equals \(\Lambda_H\). One check uses the squared index
\[
 \frac{d_Ud_{U'}}{d_Md_H}
  \big(1-\mathrm{tr}((P_U-P_M)(P_{U'}-P_M))\big)=1.
\]
There are 54, 120 and 54 such checks at dimensions one, two and three (`228` saturated diamonds total). Thus the two quotient directions give an integral basis, proving connectedness of both intersections and ruling out an additional isogeny multiplicity. Both routes have the same sign, so for different endpoints it suffices to square the ordinary matrix of arrow coefficients and require zero there.

## 3. Transform and returning products

Tensor by lines with Hermitian forms \(I\) on \(A\) and \(2I\) on \(\widehat A\). Apply the Poincare integral transform separately on the two factors. The two slope matrices are \(-P_U\) and \(-P_{U^\perp}/2\). The rank per copy is
\[
      d_U\,2^{4-\dim U}\,d_U/4 .
\]
Including multiplicities, the ranks for the rows of the table in order are \(8,8,9,16,8,8\) per vertex. Their sum is 448.

Pulling back to two standard Gaussian fourfolds by multiplication by \(2h\) on the first and \(2h(1+i)\) on the second, with \(h\) a Gaussian integer of norm \(k=1\) or 2, and twisting by \(2kI\) on both factors yields slopes \(-2kT_U\) and \(2kT_U\), giving the hyperholomorphic shape \(H\otimes S\) with \(S=-2kT_U\).

## 4. The finite certificate and the lift without ramification

Put \(c=xc_1+yc_2+zc_3\). Use \(u\) as the coefficient of the constant arrows. The polynomial certificate (`challenges/track6_nl_divisor_and_sparse_s9_sp8/fiveplane_receipts/26_conormal.json`) gives the rational \(50\)-by-\(50\) matrix
\[
                B=uB_0+xB_1+yB_2+zB_3
\]
with denominator 60. It satisfies \(B^2=0\) across all distinct endpoints and solves the returning equations
\[
 \begin{split}
 \sum_{U\subset W} B_{WU} B_{UW}\otimes P_e/r
       &=\tfrac u2\, I_{m_W}\otimes P_W c P_W,\\
 \sum_{W\supset U} B_{UW} B_{WU}\otimes rP_e
       &=u\, I_{m_U}\otimes (I-P_U)c(I-P_U),
 \end{split}
\]
whose combination \(\tfrac u2(P_U c P_U-(I-P_U)c(I-P_U))=\tfrac u4(cT_U+T_Uc)\) is proportional to minus the curvature in the period \(uc\). Assigning integral weights in \([-2,2]\) to the 48 vertices (where \(u\) raises weight by 1 and linear coefficients lower weight by 1) and conjugating by \(u^{-j}\) on weight \(j\) removes the quadratic base change, producing an ordinary filtered holomorphic vector bundle algebraic at the Gaussian point by GAGA and lifting across five independent unramified period coordinates.

## 5. Assembly on the sixteenfold and matched nodal determinants

Identify \(\mathbb R^8=\mathbb R^4\otimes\mathbb R^2\) and pull back across the six embeddings \(M=I_4\otimes a+J_*\otimes b\) (`6 * 448 = 2,688` active ranks) plus `12` neutral lines for \(C_4,C_5\), giving total rank `2,700` with \(c_1=c_3=0\) and \(\operatorname{ch}_2=512 Z\). In `27_fiveplane.json`, across 14 cut degrees \(72\le t\le 1152\) (\(a=12t+72\)), the general determinant on \(X_4\subset B\) has defect `1`, primitive pushforward \(-512P_0/5\), and augmented jet-rank gain `1`. The first-order unramified period dimensions across the five matched rank-2,700 presentations are `0, 2, 4, 2, 5` (`0, 4, 4, 5, 5` allowing ramification), leaving **two** genuine obstructed `Spin(2, 7)` directions (`1,158` full-rank `8x8` slope gaps).


---

# One algebraic period ray suffices (Hyperbolic Ax-Lindemann single-ray reduction)

## 1. A smaller sufficient test for the entire seven-dimensional family

Use the marked Gaussian point and the graph coordinates of the trace proof and the symmetric chart above. Write \(g_0,g_1,g_2,\ldots,g_6\) for the seven lowerings in that order. One can use **one fixed direction**, even before knowing the bundle (`[T2]`/`[T3]` conditional on Hyperbolic Ax-Lindemann, `Klingler, Ullmo, and Yafaev 2016` Theorem 1.6; finite field and nilpotent-Clifford identities verified standalone in `verify_spin27_fiveplane_subtorus_bundle.py` via `fiveplane_receipts/28_singleray.json`). The following choice keeps the last five Clifford coefficients on a null quadric.

Let \(\alpha=\zeta_7+\zeta_7^{-1}\) (`x^3 + x^2 - 2x - 1 = 0`) and put
\[
   \alpha_1=\alpha,\quad \alpha_2=\alpha^2-2,\quad
   \alpha_3=1-\alpha-\alpha^2,\quad \delta=\sqrt{-7}.
\]
Take
\[
 \begin{split}
 a&=(1-4\alpha_1,\ 1-4\alpha_2,\ 1-4\alpha_3,\
                   \delta(1+2\alpha_3),\ 2\delta\alpha_1),\\
 A_*&=\delta g_0+\sqrt2 g_1+\sum_{j=1}^5 a_j g_{j+1}.
 \end{split}
\]
Suppose an algebraic vector bundle on the marked fiber has second character a horizontal combination of \(Z\) and \(\theta^2\) with a nonzero \(Z\) coefficient. A formal lift of that bundle along \(tA_*\), even after finite ramification, suffices for algebraicity of \(\Xi\) on the whole connected family. In particular, for a hyperholomorphic starting bundle the single finite problem is
\[
                    b^2=-o_{A_*},\qquad b\in\operatorname{Ext}^1(E,E).
\]
For any of the symmetric presentations whose first two obstructions are zero, only the last five terms in \(A_*\) enter that equation. No square identity on all possible directions is required. This is a sufficient test. The converse for a specified bundle is not asserted.

## 2. Why a single ray works

Work on a neat arithmetic level in the marked orthogonal Shimura variety and its spin cover as necessary for the abelian scheme. By `Klingler, Ullmo, and Yafaev` (`arXiv:1307.3965`, Theorem 1.6, Hyperbolic Ax-Lindemann), the Zariski closure of the projection of an irreducible algebraic subset of the bounded domain is weakly special. On the spin module the lowering blocks have pairwise zero products, so exponentiating their sum acts on the Hodge plane by the linear graph chart, giving an algebraic preimage line through the Gaussian point.

Because the ambient adjoint group is absolutely simple of type \(B_4\), any positive-dimensional proper weakly special subvariety through the base point lies in a proper special subvariety whose tangent lowering space is defined over \(\mathbb Q(i)\). Since all seven coefficients \((\delta,\sqrt2,a_1,\ldots,a_5)\) of \(A_*\) are linearly independent over \(\mathbb Q(i)\), no proper \(\mathbb Q(i)\)-defined lowering subspace contains \(A_*\), so the projection of the algebraic line \(tA_*\) is Zariski dense across all 7 dimensions.

Choosing a globally generated positive twist at the central bundle with higher cohomology zero produces a compatible formal point of one fixed relative Quot scheme over \(\mathbb C[[s]]\). Any algebraic equation vanishing on the closure of the Quot-scheme image vanishes as a power series along the convergent period ray \(tA_*\), forcing a single Quot-scheme component through the central bundle to dominate the entire 7-dimensional base.

## 3. Field and rank-4 nilpotent Clifford properties (`28_singleray.json`)

In the ordered basis \(1,\alpha,\alpha^2,\delta,\delta\alpha,\delta\alpha^2\) of \(K=\mathbb Q(\zeta_7)^+(\sqrt{-7})\), the rows \(\delta,a_1,\ldots,a_5\) have determinant \(-448\ne0\), and adjoining \(i\) and \(\sqrt2\) keeps all seven entries \(\mathbb Q(i)\)-independent. Moreover, \(a_1^2+a_2^2+a_3^2=91\) while \(a_4^2+a_5^2=-91\), so \(a_1^2+\cdots+a_5^2=0\) and the active \(8\times8\) Clifford matrix \(M_*=\sum_{j=1}^5 a_j C_j\) satisfies \(M_*^2=0\) with exact rank `4` (leading \(4\times4\) minor \(4417-1120\alpha-1904\alpha^2\ne0\)), while quadratic identities in \(a_1,\ldots,a_5\) over \(\mathbb Q\) (or \(\mathbb Q(i)\)) span only **6** dimensions (minimal for a 5D \(\mathbb Q\)-independent null vector, minor determinant `15,410,304`) instead of `15`.


## 4. A sharper rational-independence criterion and a three-equation conic pencil (`31_conic.json`)

For a nonisotropic seven-coordinate lowering line \(z\) (\(z\cdot z\ne0\)), **rational** linear independence of the seven entries already implies Zariski density. In the symmetric chart, complex conjugation of the lower block \(g(z)=\sum z_j g_j\) in the real Lie algebra gives the upper block \(-g(\bar z)\), and twice bracketing puts
\[
        g(z)g(\bar z)g(z)=(z\cdot z)g(\bar z)-2(z\cdot\bar z)g(z)
\]
inside any special tangent space containing \(g(z)\). When \(z\cdot z\ne0\), this forces \(g(\bar z)\) into the same tangent space, so any \(\mathbb Q(i)\)-linear relation yields a nonzero \(\mathbb Q\)-linear relation on \(z\).

Put
\[
   a(t)=(t^2,\ it^2,\ 1-t^2,\ i(1+t^2),\ 2t),\qquad
   z=(i\alpha,\ \sqrt2,\ a(\alpha)).
\]
Then \(a(t)\cdot a(t)=0\) identically, \(z\cdot z=2-\alpha^2\ne0\), and in the basis \(1,\alpha,\alpha^2,i,i\alpha,i\alpha^2\) of \(F(i)\) the determinant of \(i\alpha,a(\alpha)\) equals `2` (`\sqrt2 \notin F(i)` since \([F:\mathbb Q]=3\) is odd). Both the \(\mathbb Q(i)\)-span of \(a(\alpha)\) and the \(\mathbb Q(i)\)-span of its pairwise products achieve the minimal dimension **3**. Writing \(U=C_1+iC_2\), \(V=C_3+iC_4\), \(W=C_3-iC_4\), and \(D=C_5\),
\[
       C(a(t))=V+2tD+t^2(U-W)
        =\bigl(I+\tfrac t2 DW\bigr)(V+t^2 U)\bigl(I-\tfrac t2 DW\bigr)
\]
squares to zero with rank `4` everywhere (\(\{C(a(t)),W\}=4I\)). Consequently, on any hyperholomorphic starting bundle \(E\) with both automatic obstructions zero and \(\operatorname{ch}_2(E)=c Z+c'\theta^2\) (\(c\ne0\)), finding **two** classes \(b,c\in\operatorname{Ext}^1(E,E)\) satisfying the **three equations**
\[
              b^2=-o_V,\qquad bc+cb=-2o_D,\qquad c^2=-o_{U-W}
\]
gives \((b+\alpha c)^2=-o_{C(a(\alpha))}\) and propagates \(\Xi\) across all `7 / 7` `Spin(2, 7)` period dimensions.

---

# Trace reduction and generalized-eigenspace PSD centrality on the `E_8` conormal flag (`29_layers.json`, `30_spectrum.json`)

## 1. Reduction of plane operators to pairs and saturated triangles

Move to eight spatial dimensions with the even unimodular lattice \(\Lambda=E_8\), polarizations \(I\) and \(hI\) (\(h=8\)), and consecutive inclusions \(0\subset v\subset W\) of lines and planes (`LAYERS.md`). At a plane \(W\) with oriented lattice basis and linear form \(\ell_v(x)=\det(v,x)\), the incoming equation from lines \(v\subset W\) is
\[
                   \sum_{v\subset W} D_v\otimes\ell_v^2=I_{m_W}\otimes C|_W,
                   \qquad D_v=B_{Wv}A_{vW},
\]
with \(D_v D_w = D_w D_v = 0\) whenever \(|\det(v,w)|>1\). Choosing a ray \(v\) of maximum primitive Euclidean length in any auxiliary integral basis of \(W\cap E_8\) leaves at most two saturated neighbors \(w_0+nv\) (\(\det=+1\)) whose projections lie strictly between \(-1\) and \(1\); linear independence of three points on the Veronese conic forces all \(D_v\) to act by scalars on every simple subquotient. Hence trace sums decompose into orthogonal **pairs** (\(v\perp w\), \(v^t C w=0\)) and **saturated triangles** (\(v,w,u=w-v\)).

## 2. Positive integer `E_8` trace witness through squared length six and the generalized-eigenspace PSD obstruction

On the `120` shortest \(E_8\) rays alone, the `31` local columns have rank `30` (augmented rank `31`, infeasible). Enlarging to all `4,560` primitive \(E_8\) rays of squared lengths `2, 4, 6` (`5` symmetry orbits, `20,677,320` saturated pairs out of `20,789,040` ordered pairs, `1,285,900` candidate plane labels in `88` symmetry types; verified by `layer_replay.cpp`), `29_layers.json` gives an exact positive integer solution `W > 0` (`93` columns, `51` independent linear and null-quadratic moment equations, minimum capacity slack `8`).

However, decomposing multiplicity spaces into generalized eigenspaces of the block-diagonal ordinary square \(R^2\) (`LAYERS.md` Section 5, `30_spectrum.json`) yields a basis-free rational positive-semidefinite centrality law: writing each generalized eigenvalue as \(\lambda = a\cdot d_\lambda\) (\(d_\lambda\in\mathbb Q^5\)) and \(s_v = m_v t_v + \sum_{W\ni v} m_W \operatorname{coeff}(h_{W,v})\), any true matrix realization must satisfy
\[
       \sum_v p_v\, t_v s_v^t = 0,\qquad
       \sum_v t_v s_v^t = \sum_{\lambda} m_{0,\lambda}\, d_\lambda d_\lambda^t \succeq 0.
\]
On the `4,560`-ray integer witness of `29_layers.json`, these two \(5\times5\) rational matrices have traces `-24,375,168,000` and `-5,443,614,720 < 0`, ruling out matrix completion of that uncentered `3`-level witness before matrix search and supplying an exact linear+PSD screen for centered \(E_8\) flag designs.


## 3. Third-product quaternionic-frame exclusion of equal-length `E_8` flags (`32_frames.json`) and mixed-length directional residuals (`33_mixed.json`)

1. **Equal-length third-product obstruction (`FRAMES.md`, `32_frames.json`):** Although a single line of squared length `p = 10` (`h = 50, m_v = 16`) admits a centered positive-multiplicity local plane witness solving both linear and quadratic moment equations across all five variables (`90` saturated slots, `L in {1/10, 3/10, 1/2}`), imposing the global third-order bottom-space products `P_v P_u P_w = -h_u P_v P_w` across equal-length lines forces `rho = h / p^2 = 1/2`, decomposes each normalized ray projector `e_v = sum_{z perp v} E_{vz}` into orthogonal quaternionic-line frame idempotents, and forces `(w - v)^*(w - z) = 0`, hence `L = 1 - |v^* w|^2 = 1/2` on every positive-angle triangle, contradicting the required angular moment ratio `sum L^2 / sum L = (6 rho) / (16 rho) = 3 / 8`.
2. **Mixed-length corner-sum identity and directional single-ray residual (`MIXED.md`, `33_mixed.json`):** Allowing unequal squared lengths `p, q, r` with symmetric quadratic residual `R_v = sum_{W ni v} m_W H H^T - m_v (6 h I + t t^T)` satisfies the exact corner-sum identity
   \[
     \sum_v \frac{(5 t_v t_v^T - p_v^2 I) : R_v}{p_v}
       = -5 \sum_{\triangle} m_W L \left(\frac{(p-q)^2}{r} + \frac{(q-r)^2}{p} + \frac{(r-p)^2}{q}\right) \le 0.
   \]
   Requiring `a^T R_v a = 0` on the **entire** null quadric forces `R_v` to be scalar, making the left-hand side `0`, separating unequal lengths into non-interacting blocks, and reducing back to the closed equal-length system. By contrast, evaluating only along a **single dense ray** allows a nonzero, nonscalar residual `R_v` (such as `R_v = diag(64, 0, 64, 64, 64)` with `(5 t^T R_v t - p^2 tr R_v)/2 = -512 != 0` in `33_mixed.json`) annihilated specifically by the target null direction `a`.

---

# Fixed-period zero-RHS quiver stability and the optimal `3 / 4` quaternionic-surface bundle (`34_stability.json`, `35_projection.json`)

## 1. Zero-RHS fixed-period stability criterion (`[T2]`/`[T3]`, `34_stability.json`)

Suppose a direct sum on the marked Gaussian sixteenfold is
\[
       D = \bigoplus_i D_i \otimes V_i,
\]
where the \(D_i\) are pairwise nonisomorphic slope-zero stable hyperholomorphic vector bundles for the marked polarization, and suppose \(c_1(D) = 0\) and \(\operatorname{ch}_2(D) = a Z\) with \(a \ne 0\) (\(Z = \Xi + L^2\)). Write \(b \in \operatorname{Ext}^1(D, D)\) in bases of \(\operatorname{Ext}^1(D_i, D_j)\) so each coefficient is a matrix arrow \(V_i \to V_j\), and call \(b\) **irreducible** if the only systems of subspaces \(W_i \subset V_i\) preserved by all arrows are \(0\) and the entire system \(V_i\).

- **Sufficient fixed-fiber equation (`[T2]` deformation + stability proof, `[T3]` `7 / 7` propagation via hyperholomorphic twistor rotation):** To propagate \(\Xi\) across all `7 / 7` `Spin(2, 7)` period parameters, it suffices to find **one irreducible system on the fixed marked fiber satisfying**
  \[
            b^2 = 0
  \]
  in the ordinary Yoneda algebra of the fixed fiber (zero right-hand side, allowing nonzero vertex loops, multiple arrows, and arbitrary finite dimensions \(\dim V_i\)).
- **Proof mechanism:** By the flat-torus all-orders Yoneda theorem (`16_curved.json`) at \(A = 0\), \(b^2 = 0\) gives a formal bundle deformation of \(D\) on the fixed marked fiber with first derivative \(b\). If the geometric generic fiber had a destabilizing subsheaf of smaller positive rank and slope \(\ge 0\), properness of relative Quot after finite ramification \(s = r^e\) specializes its saturated kernel off codimension \(\ge 2\) to a direct summand \(D' = \bigoplus_i D_i \otimes W_i\) (because \(D_i \not\simeq D_j\) are pairwise nonisomorphic stable slope-zero bundles). Comparing local graph transition coordinates at order \(e\) forces the \(D' \to D''\) block of \(b\) to be a coboundary off codimension \(\ge 2\), hence globally zero by Hartogs injectivity on \(H^1(\operatorname{Hom}(D', D''))\), contradicting irreducibility of \(b\). Taking complex points of a finite-type Quot component outside the countable union of proper destabilizing Quot images produces an actual complex slope-stable bundle on the marked Gaussian fiber with \(c_1 = 0\) and \(\operatorname{ch}_2 = a Z\), which carries a hyperholomorphic Hermitian-Einstein connection and rotates across all `7 / 7` spin directions (`TWISTOR.md`).

## 2. Exact irreducibility locus of the 48-vertex `D_4` system and six moving rank-448 slope-stable bundles (`[T2]`, `34_stability.json`)

On the `48`-vertex (`50`-row) `D_4` conormal quiver (`26_conormal.json`) with \(u = 1\), the Mukai-transformed vertex bundles are simple, projectively flat, and pairwise nonisomorphic by distinct slope cohomology classes. Their arrow system is irreducible if and only if
\[
       x y z \prod_{\eta, \nu = \pm 1} (x + \eta y + \nu z) \ne 0.
\]
Off these `7` exceptional planes in \((x, y, z)\), all `240` directed internal arrows among the `46` multiplicity-one core vertices are active (`46 x 46 = 2,116` ordered pairs reachable) and the `4` constant `2 x 2` endpoint minors equal \(\pm 3,600 \ne 0\). Because the two extreme vertices live on opposite abelian fourfold factors \(A_1 \times A_2\), no nontrivial finite-abelian deck character \(P\) can satisfy \(D_i \simeq D_i \otimes P\) simultaneously at both extremes (verified explicitly through torsion order `96`, \(96^{16}\) characters). Consequently, pullback along all finite deck isogenies and orthogonal-complement product covers preserves irreducibility: **all six rank-448 active groups** in the `5 / 7` bundle (`27_fiveplane.json`) deform to genuine slope-stable vector bundles across the five-plane (though no single rank-448 group alone has \(\operatorname{ch}_2 = a Z\), and the `12` neutral lines have \(c_1 \ne 0\)).

## 3. Optimal `3 / 4` quaternionic-surface stable bundle and the `-8` degree-1 eigenspace bound (`[T2]`, `35_projection.json`)

Can an irreducible \(b^2 = 0\) sum of rank-1 hyperholomorphic line pairs \(L_M \oplus L_M^{-1}\) pulled back from quaternionic abelian-surface quotients of \(E_i^{16}\) reach \(\operatorname{ch}_2 = a Z\)? Under the unitary exterior norm on \(\Lambda^2 P\) where real \((2, 2)\)-forms correspond to minus their \(120 \times 120\) Hermitian matrices (`T` for \(Z = \Xi + L^2\), with \(\|T\|^2 = 7,680\)), `T` decomposes across the four `Spin(7)` Clifford-color packets \(g_S (I_8 \otimes w) \varepsilon\) as:

| Clifford degree \(\|S\|\) | Color \(w\) | Multiplicity | Eigenvalue of \(T\) | Eigenvalue of \(7 Y\) |
|---:|---|---:|---:|---:|
| `0` | \(I\) | `1` | `48` | `420` |
| `1` | \(X, J, H\) | `21` | **`-8`** | `0` |
| `2` | \(X, J, H\) | `63` | `8` | `40` |
| `3` | \(I\) | `35` | `0` | `12` |

- **Exact cone bound (`3 / 4` of \(\|T\|^2\)):** Every quaternionic line projector \(P_x = x x^\dagger + (\varepsilon \bar{x})(\varepsilon \bar{x})^\dagger\) with exterior unit vector \(u = x \wedge (-\varepsilon \bar{x})\) and real \(8 \times 4\) coordinate matrix \(A\) (\(r = \operatorname{tr}((A^t A)^2) \ge 1/4\)) has packet weights \((1/8,\ p,\ 1 - r - p,\ r - 1/8)\) with \(p \ge 0\), forcing
  \[
      \langle T - Y,\ u u^\dagger \rangle = 1 - 4 r - \frac{72}{7} p \le 0,
      \qquad \langle T - Y,\ Y \rangle = 0.
  \]
  Hence \(Y\) is the unique closest point to \(T\) in the entire cone of real or irrational quaternionic-surface line sums, capturing \(\|Y\|^2 = 5,760 = \frac{3}{4} \|T\|^2\) (up from \(\|U_0\|^2 = 3,840 = \frac{1}{2} \|T\|^2\) for fully symmetric real covectors) while missing \(\|T - Y\|^2 = 1,920\) supported on the `21`-dimensional degree-1 `-8` eigenspace (and \(7 Y\) itself has spin-lowering Gram matrix \(138,240 I_7\), giving zero spin motion).
- **Explicit irreducible `b^2 = 0` realization of `Y` (`392` Gaussian frames):** Seven cyclic `4`-tuple color-matching patterns (`49` commuting triple-involution frames \(\times 8\) sign characters \(= 392\) distinct rank-2 projectors \(P\) and even Gaussian Hermitian slopes \(M = 16 i (\sum g_j) P\)) achieve \(-\sum \Lambda^2 M = 448 Y\) exactly (`840` total weight). Choosing orthogonal dual \(\operatorname{Ext}^1\) vectors (\(b_j^2 = 0\) under the surface Serre pairing across dimensions `16, 32, 48, 64, 128, 192`) on the tensor product \(\bigotimes_{j=1}^{392} (L_{M_j} \oplus L_{M_j}^{-1})\) gives an **irreducible \(b^2 = 0\) system** (`76,636` anticommuting factor pairs vanish; `784` distinct bit-flip slope differences generate the full matrix-unit algebra), producing a genuine slope-stable vector bundle with \(c_1 = 0\) and normalized second character \(448 Y\).
- **Sharp structural consequence for `Hypothesis H1`:** Any fixed-fiber irreducible \(b^2 = 0\) quiver system \(D = \bigoplus_i D_i \otimes V_i\) achieving \(\operatorname{ch}_2(D) = a Z\) (`100%` of \(\|T\|^2 = 7,680\)) must use higher-rank (`rank >= 2` or Mukai-transformed higher-dimensional subtorus) stable hyperholomorphic building blocks \(D_i\) whose second Chern character places negative exterior-matrix weight on the `21`-dimensional degree-1 colored eigenspace where \(T\) has eigenvalue `-8`.

---

# Filtered complex linearization, minimum `5`-level height classification, and a `4`-vertex cycle breaking the `3 / 4` surface cone (`36_heights.json`, `37_cycle.json`, `38_orbit.json`)

## 1. Two-step extension linearization, complex-cohomology collapse, and all `512` minimum width-`5` heights (`[T2]`, `36_heights.json`)

1. **Two-step extension linearization:** Let \(D = D^0 \oplus D^1\) be a two-weight direct sum of slope-zero hyperholomorphic bundles with extension class \(b_0 : D^0 \to D^1[1]\). Keeping the central nilpotent operator \(x_0 \in B = \ker d'\) inside the twisted two-differential complex \((M, d + [x_0, -])\) reduces the moving-period equation over any complete parameter ring to \(b(\tau)^2 = -o_{A(\tau)}(D)\) with \(b(0) = b_0\). In particular, an ordinary two-step extension lifts unramified over a linear subspace \(W\) if and only if its first-order Atiyah obstruction vanishes on \(W\), if and only if for each basis vector \(A \in W\) there exists a reverse class \(c_A \in \operatorname{Ext}^1(D^1, D^0)\) solving the **linear equation**
   \[
            b_0 c_A + c_A b_0 = -o_A(D).
   \]
2. **Cohomology collapse of graded complexes along the dense ray:** On any graded complex \(D_i \otimes V_i^\bullet\) of fixed pairwise-nonisomorphic slope-zero stable hyperholomorphic summands with filtration-raising differential, decomposing \(b = X_0 + X_1 + X_2 + \cdots\) by Ext degree over \(\mathbb C((t))[\sqrt{t}]\) along the single dense Ax-Lindemann ray \(t A_*\) (`28_singleray.json`) yields \(X_0^2 = 0\), \(X_0 X_1 + X_1 X_0 = 0\), and \(X_1^2 + X_0 X_2 + X_2 X_0 = -t\, o_{A_*}(D)\). Passing to the cochain cohomology of \(X_0\) eliminates \(X_0 X_2 + X_2 X_0\) and induces an **ordinary unshifted bundle square \((X_1 / \sqrt{t})^2 = -o_{A_*}\)** in each cochain degree; by the Euler identity on each multiplicity complex, at least one cochain degree carries a nonzero \(Z\)-component.
3. **Exact `5`-level minimum width classification (`36_heights.json`):** Enumerating all neighbor-compatible integer height assignments on the `48` `D_4` vertices (`8,680` candidates: `64` of width `3`, `688` of width `4`, and `7,928` of width `5`) against the `168` two-step internal diamonds proves that **zero** width-`3` or width-`4` height assignments survive (`752` explicit mixed-path failures; dimension-parity two-step weights achieve rank `167 / 168 / 170`, lifting only `1 / 3` active directions), whereas **all `512 = 8 \times 2^6` surviving width-`5` assignments** (`16` real two-letter Pauli conjugations giving `8` patterns times `2^6` independent flips of the `6` valency-`4` planes) achieve full rank `165 / 168 / 168` and solve the complete polynomial square.

## 2. Four-vertex Mukai-Poincare cycle breaking the `3 / 4` surface-cone bound to `1029 / 1168` (`88.10%` of \(\|Z\|^2\), `[T2]`, `37_cycle.json`, `38_orbit.json`)

1. **Strongly connected `4`-vertex `b^2 = 0` cycle on `E_i^2 x E_i^2` (`37_cycle.json`):** Using the relative Mukai-Poincare transform of four symmetric Gaussian graph sheaves \(\Gamma_{S_0}, \Gamma_{S_1}, \Gamma_{S_2}, \Gamma_{S_3} \subset E_x^2 \times E_y^2\) (`\sum S_j = 0`, \(d = -1 + i\), Hermitian matrices \(M(S_j) = \bigl(\begin{smallmatrix} 0 & S_j \\ \bar{S}_j & 0 \end{smallmatrix}\bigr)\)) connected by single \((1 + i)\)-torsion divisor components (\(\delta = (1 + i)/2\)) along the four nonreal norm-`2` Gaussian step rows \((1, 0), (0, 1), (1, 1 + i), (1 - i, 1)\) (\(q r = 2\), classified exhaustively among single-component disjoint-return squares), every returning edge product vanishes while opposite-vertex routes intersect transversely at \((0, 0), (\delta, 0), (\delta, \delta), (0, \delta)\) with local Koszul determinants \((i, -1, i, -1)\) cancelling \((-i, 1, -i, 1)\). By the zero-RHS stability theorem (`34_stability.json`), this strongly connected `4`-line system deforms to a **slope-stable rank-`4` bundle** on \(E_i^4\) whose normalized second character \(C = -\frac{1}{4}\sum_{j=0}^3 \Lambda^2 M(S_j)\) has indefinite extreme \(2 \times 2\) minor determinant **`-4 < 0`** (`Hilbert-Schmidt norm^2 = 568`), strictly outside the surface projector cone.
2. **Pell quaternionic two-plane tower and `1029 / 1168` (`88.10%`) `Spin(7)` orbit bundle (`38_orbit.json`):** Pulling the `4`-vertex cycle back along the integer quaternionic two-plane family \(X = U \bigl(\begin{smallmatrix} a & (-1+i)b \\ (-1-i)b & a \end{smallmatrix}\bigr)\), \(L = [X, -\varepsilon \bar{X}]\) and taking the translated tensor product across the `256 x 2,520 x 3 = 1,935,360` quaternionic Clifford-permutation unitaries (common Gaussian integral scale `16`) yields an **irreducible \(b^2 = 0\) slope-stable vector bundle on the marked Gaussian sixteenfold** whose trace vector across the `(1, 21, 63, 35)` `Spin(7)` eigenspaces is
   \[
        (k,\ -h,\ 6 k + h,\ k), \qquad
        h = 24(a^2 - 2 b^2)^2 > 0, \qquad
        k = h + 32(a^2 - 4 a b + 2 b^2)^2.
   \]
   Unlike every quaternionic-surface sum (where the degree-`1` trace was \(\ge 0\)), this rank-`4`-subtorus bundle places **strictly negative trace `-h < 0`** on the `21`-dimensional degree-`1` `-8` eigenspace! Iterating the Pell update \((a, b) \mapsto (3 a - 2 b, a - b)\) (\(a^2 - 4 a b + 2 b^2 = \pm 1\), \(u = h / k \to 1\)) drives the squared cosine capture of \(Z = \Xi + L^2\) strictly above `3 / 4 = 0.75` to **`0.88099315`** at \((a, b) = (665857, 195025)\), converging to **`1029 / 1168` (`88.10%`)** (while the spin-derivative Gram matrix `(4976640 k^2 - 2764800 k h + 460800 h^2) I_7` remains positive definite because quaternionic-rank-`2` pullbacks satisfy \(\tau_3 = \tau_0 = k > 0\), whereas \(Z\) has traces `24 * (2, -7, 21, 0)` with \(\tau_3 = 0\) and \(\tau_1 / \tau_0 = -7 / 2\), isolating connected complex-rank-`>= 8` / full-rank-`16` hyperholomorphic step cycles as the exact target to reach `100%` of \(Z\)).

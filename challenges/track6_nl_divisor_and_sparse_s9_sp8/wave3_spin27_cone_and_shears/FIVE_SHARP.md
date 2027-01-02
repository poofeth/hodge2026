# The square-root exponent is sharp on the whole fourfold

There are three-term monads of bundles on the **whole** relative fourfold over each thickened union \(R_h\), and over each joined base \(S_h\), with both end maps nonsplit on the center. They have exact integral cohomology class \(5+\xi_h|_X\) or \(5+y_h|_X\) for [the fixed tower](WHOLE_TOWER.md), with no further multiplier. The outer lines have twists \(-p,p\), and the maximal slope of the rank-five cohomology on the center satisfies
\[
                    c\sqrt p\ \le\ \mu_{\max}\ \le C\sqrt p.           \tag{1}
\]
The constants are positive and independent of \(h\). At each \(h\) this works for every sufficiently large \(p\) divisible by 16. The starting threshold may depend on \(h\). In particular the exponent in [the two-end lower bound](OPPOSITE.md) is sharp with the **full character** in rank five. This result concerns the exponent. The construction does not attain the known lower constant or supply a bounded representative.

For comparison the [linear estimate](OUTSIDE_GAP.md) requires an extra sign on the fourth moment of a filtration of the middle. Here a rank-two quotient on a divisor supplies a large positive fourth character in a rank-five bundle of small slope. A four-row matrix then produces the monad. All sections used in the proof come from the full base.

## The three degrees

Write \(L=\Theta^e\) for one relatively very ample line, \(L_j=L^j\). Use units of \(L\) for the slopes. Let \(V\) be any rank-five representative of the desired class at the chosen order, with trivial determinant, given by [the rank reduction](INTERLEAVE.md). Let \(p\) be divisible by 16 and set
\[
         l=p/16,\qquad d=2048,\qquad t=\lceil c_0\sqrt p\rceil .
\]
The constant \(c_0\ge1\) will be chosen large and then held fixed. On the full family choose a divisor \(D\) of \(L_d\) smooth on the center. On \(D\) take four sections of \(L_l\) without common zero, giving a map to projective three-space. These choices are possible by generation, dimension and properness over a local base.

On projective three-space the bundle \(G\) defined by
\[
                 0\to\mathcal O\to\Omega^1(2)\to G\to0
\]
is the null correlation bundle twisted by one. The first map uses a nondegenerate alternating form on a four-dimensional space. At a point represented by a vector its contraction is nonzero and annihilates that vector, so this is a subbundle inclusion by the Euler sequence. The same sequence gives \([\Omega^1(2)]=4[\mathcal O(1)]-[\mathcal O(2)]\). The contractions of all alternating forms generate \(\Omega^1(2)\). Thus \(G\) is generated, has rank two and determinant \(\mathcal O(2)\). Define \(F\) on \(D\) by pulling back \(G\) and twisting by \(L_t\). In particular \(F^\vee=F(-2l-2t)\). For the inclusion \(i:D\to X\) put
\[
            Q=[i_*F]=(1-L_{-d})(4L_{l+t}-L_{2l+t}-L_t).
\]
This equality holds integrally by the Cartier sequence and the two displayed bundle computations. Here \(i_*F\) is perfect since \(D\) is Cartier.

The rank-zero list needed in the [four-moment construction](MOMENT_COST.md) is
\[
                    P= Q+L_p-L_{p-1}+L_{-p}-L_{1-p}.                 \tag{2}
\]
Its first moment is \(2d\). For the second, third and fourth write \(U_k=4(l+t)^k-(2l+t)^k-t^k\). Then
\[
 \begin{aligned}
 m_2 &= 2d U_1-2d^2+4p-2,\\
 m_3 &= 3d U_2-3d^2 U_1+2d^3,\\
 m_4 &= 4d U_3-6d^2 U_2+4d^3 U_1-2d^4+8p^3-12p^2+8p-2 .
 \end{aligned}                                                        \tag{3}
\]
The two key identities are
\[
                 U_2=4lt+2t^2,\qquad U_3=-4l^3+6lt^2+2t^3 .
\]
There is no \(l^2t\) term. Also \(16d l^3=8p^3\), so the terms of order \(p^3\) cancel exactly.

Consequently for \(p\ge c_0^2\) the size \(R\) in the four-moment construction is at most \(C_1\sqrt{c_0}\sqrt p\) for an absolute \(C_1\). Indeed the moments from degree two on are \(O(p), O(c_0 p^{3/2}), O(c_0^2 p^2)\) in this range. Apply that construction to obtain \(E\) of rank five with
\[
                    [E]=[V]+P,\qquad \det E=L_{2d}.
\]
The maximum absolute twist in its auxiliary presentation, and generating twists for \(E,E^\vee\), are bounded by \(C_2(A+\sqrt{c_0}\sqrt p)\), where \(A\) depends on the starting bundle. First choose \(c_0\) so large that \(C_2\sqrt{c_0}<c_0/4\), then \(p\) sufficiently large at this order. Thus \(E,E^\vee\) are generated at twist \(t\), even if \(A\) is very large. In particular \(E^\vee\otimes F\) on \(D\) is generated. The higher cohomology on the center of \(E^\vee(k)\) vanishes for \(k\ge p/4-d\) by the last part of the four-moment proof. The same holds for \(E(k)\) by its resolution (2) there and Serre vanishing for the fixed \(V\). These uses only require increasing the threshold on \(p\) for the fixed starting bundle.

## The modification

Take a general surjection \(E|_D\to F\) and write
\[
           U=\ker(E\to i_*F),\qquad K=\ker(E|_D\to F).
\]
The locus of failure on \(D\) has expected codimension four, greater than its dimension three, by generation of the Hom bundle. Thus the required surjection exists. The kernel \(U\) is a bundle by the local form of a quotient onto a bundle on a Cartier divisor. We have
\[
 \begin{split}
    &E(-d)\subset U\subset E,\qquad \det U=1,\\
    &[U]=[V]+L_p-L_{p-1}+L_{-p}-L_{1-p}.
 \end{split}                                                          \tag{4}
\]
In particular both signs of the slope spread are bounded in magnitude by \(t+d\) in the sense that all central slopes lie in \([-t-d,t]\). The positive part uses \(E^\vee(t)\), the negative part uses \(E(t)\) and dualization of \(E(-d)\to U\).

We claim that \(U^\vee(p/4)\) and \(U(p-1)\) are generated on the center by sections on the full base. For the first use
\[
           0\to E^\vee\to U^\vee\to i_*F^\vee(d)\to0 .
\]
This follows by local duality for a Cartier equation, or by dualizing a local two-term resolution. After the twist, the last term is generated since \(p/4+d\ge2l+t\). For the second use
\[
           0\to E(-d)\to U\to i_*K\to0 .
\]
Contraction gives a surjection
\[
            \Lambda^3 E|_D\otimes(\det F)^{-1}\longrightarrow K.
\]
In a local splitting wedge a kernel vector with two lifts of a basis. Thus \(K(p-1)\) is generated since \(p-1\ge 2l+2t+3t\). In both sequences the left term after twisting is generated and has vanishing first cohomology, using the bounds just proved. These vanishings hold on the full base by properness, flatness and cohomology and base change over the local ring. For example a perfect direct image with no positive cohomology on the closed fiber can be represented with no positive terms by cancellation in a minimal free complex. Hence the required sections lift. This proves both claims.

## The monad and its product

Choose sections \(s_+,s_-\) of \(L\) cutting smooth divisors meeting transversely on the center, and denote their intersection there by \(S\). Take a general four-row map and a row of coefficients
\[
      R:U\to L_{p/4}^{\,4},\qquad
      T:L_{p/4}^{\,4}\to L_p .
\]
Set \(u=T R\). The signed maximal minors of \(R\), using \(\det U=1\), give a column \(v_0:L_{-p}\to U\) with \(R v_0=0\). For a section \(v'\) of \(U(p-1)\) define
\[
   B=U\oplus L_{p-1}\oplus L_{1-p},\qquad
   L_{-p}\xrightarrow{\ \alpha\ } B\xrightarrow{\ \beta\ }L_p ,
\]
\[
        \alpha=\begin{pmatrix}v_0+s_+v'\\-u v'\\s_-\end{pmatrix},
           \qquad \beta=(u,\ s_+,\ 0).                                \tag{5}
\]
All entries are sections of the indicated Hom bundles. The product is \(T Rv_0+s_+u v'-s_+u v'=0\) as a polynomial identity over the entire base, with no first-order truncation.

Here is the check that (5) is a monad everywhere. It suffices to check the center, since rank failure would have closed image in the local base. Sections are taken in finite-dimensional spaces lifting over that base and spanning the respective fibers on the center. The choices can be made in sequence.

* On \(s_+=0\) the four-row matrix has rank four except on a set of dimension at most one, where it has rank three. Indeed the two rank-drop codimensions are two and six. Its rank-three set meets \(S\) in at most finitely many points, by the same incidence count on the fixed surface.
* On the rank-four stratum \(TR=0\) imposes four equations on \(T\) at a point. On the rank-three stratum it imposes three. Both counts exceed the respective dimensions three and one. Thus \(u\) is nowhere zero along \(s_+=0\), so \(\beta\) is surjective everywhere.
* For \(\alpha\) only \(s_-=0\) needs checking. Away from \(s_+=0\) the first component being zero imposes five independent equations on \(v'\), more than three. On \(S\) the first component is \(v_0\), which vanishes only at those finitely many rank-three points. At each such point require \(u v'\ne0\), possible since \(u\ne0\) and \(U(p-1)\) is generated by the allowed sections. Thus \(\alpha\) is a subbundle inclusion.

This last condition uses the second entry of the column. Discarding it and testing just the cofactors on the surface would leave the rank-three points untreated. There are **five** signed minors of the four-row matrix.

## Class, nonsplitting and both slope bounds

Let \(W\) be the cohomology bundle. By (4) and (5),
\[
                     [W]=[U]+L_{p-1}+L_{1-p}-L_p-L_{-p}=[V].
\]
This equality includes every nilpotent order in the chosen base and is integral. The two end maps have no splittings on the center since
\[
       \operatorname{Hom}(L_p,B)=0,\qquad
       \operatorname{Hom}(B,L_{-p})=0
\]
by the slope bounds on \(U\) and \(t+d<p\). In fact both first cohomology groups \(H^1(W(-p))\) and \(H^1(W^\vee(-p))\) on the center are nonzero. For the first, a splitting of \(B/\alpha(L_{-p})\to L_p\) would lift to \(B\) by \(H^1(L_{-2p})=0\), which follows from duality and Kodaira vanishing. Apply the same argument to the dual.

The end degrees in (5) do not force a high slope of order \(p\). For a vector \((x,y,z)\) in \(\ker\beta\), take
\[
                     s_-x-z(v_0+s_+v')\in U(1).
\]
This vanishes on \(\alpha\) and induces an injection \(W\to U(1)\) on the center. Indeed where both \(s_+,s_-\) are nonzero, kill \(z\) by subtracting the column and solve uniquely for \(y\) using the row. This gives an isomorphism there, and \(W\) is torsion-free. Thus
\[
                          M=\mu_{\max,L}(W)\le t+1.                  \tag{6}
\]
Conversely \(x\mapsto(s_+x,-u x,0)\) gives an injection \(U(-1)\to W\) by the same open calculation. Hence \(M\ge\mu_{\max,L}(U)-1\).

For the lower bound use [the two-end estimate](OPPOSITE.md) in principal units with degrees \(ep\), maximal slope \(eM\) and branch unit one. In the large-\(p\) range of (6) it gives
\[
          10e^2M^2+8b/5\ \ge\ 2ep-5eM-2 .
\]
Here \(b\) is the fixed coefficient of \(Z\) in the central character and the nonnegative defect was discarded. Thus \(\liminf M/\sqrt p\ge1/\sqrt{5e}\) along the examples. This proves (1).

The new middle term can also be recognized numerically. Up to the fixed term from \(V\), its rank-five block \(U\) has
\[
     \frac{24\int_X \operatorname{ch}_4(U)}{\int_X c_1(L)^4}
                          =8p^3-12p^2+8p-2.
\]
The fourth powers of its five slopes sum to \(O(p^2)\). This is exactly the sign that is unavailable in [the linear bound](OUTSIDE_GAP.md). The other two lines in \(B\) contribute equally to their slope and character moments. The example still has growing maximal slope as \(p\) increases. Its construction uses the initial representative \(V\) only at the chosen order and the choice of \(p\) depends on a generating twist and on vanishings for that representative.

[Check 282](receipts/282_five_sharp.json) verifies the character and generation calculations, including the missed cubic and the sign test. [Check 283](receipts/283_cofactor_monad.json) tests the zero product on a nonreduced ring, rank strata, cofactor convention and the two bundle maps used for the slope bounds.

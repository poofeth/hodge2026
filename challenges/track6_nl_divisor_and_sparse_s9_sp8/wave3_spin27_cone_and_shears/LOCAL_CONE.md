# The cutoff is sharp on a punctured ball

There is a **local** example of a singular rank-fourteen reflexive
sheaf with a hyperholomorphic connection for every metric used in
[the regularity proof](CONE.md). Work in \(V=\mathbb C^{16}\)
near zero. With \(\epsilon\) from the first marking let
\[
            R_{\rm loc}
              =\ker(V\otimes\mathcal O\xrightarrow{z^t\epsilon}
                  \mathcal O)\big/\mathcal O z ,
\]
where \(z\) is the coordinate column. The image of the row is the
maximal ideal. Its kernel is a second syzygy of the residue field,
of depth at least two, generated minimally by the 120 Koszul
relations. The column \(z\) gives a nonzero constant combination
in this generator space, since the relations start in linear
degree. The quotient has 119 minimal generators. Its depth is at
least two by the sequence with the free column, and it is locally
free away from zero. Thus it is reflexive and singular at zero.

Write \(H=I+i g(v),\ d=\sqrt{1-|v|^2}\), and let
\(h(x,y)=x^t H\bar y,\ J y=H\epsilon\bar y/d\). Then
\(h(x,Jy)=d x^t\epsilon y\). The smooth realization of the quotient
off zero is the orthogonal complement to the two columns
\(Z_z=(z,Jz)\). Let \(P\) be the orthogonal projector onto that
complement. Take the projected flat connection. It is the Chern
connection of the holomorphic quotient, since projection first
onto the holomorphic kernel and then onto the orthogonal complement
of the holomorphic line implements the two induced connections.

Here \(Z_z^\dagger Z_z=h(z,z)I_2\) with the metric adjoint. The
projected curvature on real tangent vectors \(u,v'\) is
\[
             \frac{P(Z_u Z_{v'}^\dagger-Z_{v'} Z_u^\dagger)P}
                  {h(z,z)} .
\]
This follows by differentiating \(P=I-Z_z Z_z^\dagger/h(z,z)\)
and taking the commutator of the derivatives between projectors.
The two substitutions \(u\mapsto i u\) and \(u\mapsto Ju\) right
multiply \(Z_u\) by the constant unitary matrices
\(\operatorname{diag}(i,-i)\) and
\(\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)\).
So the connection is hyperholomorphic. Its curvature is of order
\(|z|^{-2}\), square integrable in real dimension 32. This also
explains why keeping only one column would fail.

On \(\mathbb P^{15}\) the bundle is the symplectic quotient of the
tautological line in its perpendicular. Its character is
\(16-e^h-e^{-h}\) and its total Chern class is
\((1-h^2)^{-1}\), for the hyperplane class \(h\). The coefficient
in Chern index fourteen is nonzero. On the quadric times the color
line this supplies the mixed coefficient \(-2\) required in the
regularity proof. [Check 227](receipts/227_local_cone.json) tests the
projectors and curvature at the original metric and both signs of
each of the seven coordinate changes. It also rejects omission of
the second column and removal of the last Chern term.

This is sharpness for the local connection argument only. Neither
a periodic global gluing nor a global second character follows from
this construction.

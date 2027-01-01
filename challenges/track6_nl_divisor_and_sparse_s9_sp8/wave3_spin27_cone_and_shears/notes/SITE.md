# The exterior tensor of one four-coordinate site

An independent calculation determines the symmetry available before coupling the rank-448 sites. Work in two eight-dimensional spaces with ordered coordinates. For each spatial reflection \(S\), form the wedge of the four columns of \(\binom{I}{S}\) in the first space and of \(\binom{-S}{I}\) in the second. Weight this eight-vector by the original rank and sum. Call the result \(\phi\). This is the same two-minor encoding of the character as in [the rotation argument](ROTATION.md), with a fixed swap of the rows on the second copy.

There are **21** independent trace-zero infinitesimal matrices fixing \(\phi\). There are **seven** independent two-forms whose contraction with \(\phi\) vanishes. These are dimensions of two particular linear maps. In particular the second count is not a period count. The [exact reader](verify_39_site.py) finds 346 nonzero entries after summation. It gets the upper bounds on the kernels from ranks 234 and 113 modulo 1009. It gets the matching lower bounds by displaying the full lists of Pauli words over the integers in [receipt 39](receipts/39_site.json). The contraction words are
\[
   IJII,\quad JIII,\quad JXII,\quad JZJJ,\quad JZXI,\quad JZZI,\quad ZJII .
\]
Multiply all but \(JIII\) on the right by \(JIII\). The resulting six matrices anticommute in pairs. Together with their fifteen products of length two they give the first kernel.

The unique additional skew Pauli word that extends the six anticommuting matrices by the same prescription is \(XJII\). Its contraction has 264 nonzero entries. There is a simple explanation for four of them. The cross matrix in this contraction is \(JII\), sending \(\binom{-S}{I}\) to \(\binom{I}{S}\). On pairing the two column sets the result is \(I+S^2=2I\). Omitting the corresponding column on each side leaves a unit anchor minor. These four coefficients have the same strict sign on every chosen reflection. Reweighting these inputs with positive masses cannot add that contraction. The coupled and symmetric-power constructions operate on several sites and require no such local linearly extended symmetry.

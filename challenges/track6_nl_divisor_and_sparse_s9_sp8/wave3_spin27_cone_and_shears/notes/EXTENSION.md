# Extending the six-class witness

The [Wave 2h six-class solution](../../../../docs/WAVE2H_DISTINCT_RAY_M3_COMPLEX_AND_BOTT_STABILIZER_HIERARCHY.md) reaches the plane layer with the prescribed masses. It fails at the very next step. The problem already occurs at **one plane of positive weight**. Allowing every possible plane from both shells still fails at that same step. Hence the four-space layer is never reached.

Use the [two traced equations](LAYER_MASSES.md) on real orthogonal reflections and the same two-shell marking. In particular each incoming normal at \(W\) lies in \(W\), and the rank-one matrices on those normals have to span all five compressed Clifford matrices on \(W\). Their common kernel is zero, since \(\sum_j(v^t C_j v)^2=|v|^4\). Thus the normals span \(W\). The identical facts apply to the outgoing normals from \(U\) in \(U^\perp\).

The specified plane has doubled ray coordinates
\[
 (0,0,0,0,0,0,0,4),\quad (0,0,0,2,-2,-2,0,-2),\quad
 (0,0,0,2,-2,-2,0,2).
\]
Its class is \(P_5\), with weight \(1/40\) per plane. There are 726 distinct three-spaces through it spanned by adding a ray of squared length 2 or 4. This enumeration is sufficient. Each plane with positive mass is spanned by at least two supported rays. A three-space with positive mass must have at least three distinct lower planes, so contains a further supported ray.

Only two of the 726 three-spaces have enough incoming directions from the prescribed six classes to span all five compressions. The two outgoing normals from the displayed plane are proportional to
\[
                     (0,0,0,1,-1,2,0,0),\qquad(0,0,0,1,2,-1,0,0).
\]
Both have zero first coordinate. Yet \(e_1\) in one-based numbering lies in the complement of the plane and has \(e_1^t C_2 e_1=1\). This fails the outgoing equation.

## Changing the plane weights

The [standalone calculation](../verify_26_extension.py) also tries all allowed planes in these two shells. It works on the doubled \(E_8\) coordinates, which are all of the same parity with sum divisible by four. Keep one sign per nonzero ray. For planes with exactly two rays \(u,v\), the incoming equation across \(u,v\) requires \(u^t C_j v=0\) for every \(j\). Retain all such planes, and all with at least three rays. This gives 89,860 planes from the earlier census and 2,160 extra two-ray planes.

To organize the enumeration the reader uses 18 scaled orthogonal matrices. It checks that they permute the rays, preserve both lengths after normalization and conjugate the five \(C_j\) by signed permutation. Their actions cover all rays starting at three representatives. At each representative group all remaining rays by projected direction in its perpendicular space. Expand these planes by the permutations to obtain 28 orbits. This is only for counting and running identical local tests once. No symmetry of proposed weights or labels is required.

Through a representative plane group additional rays by projected direction once more. Inside each resulting three-space list all currently available planes using their ray pairs. Compute the incoming equations in any three-vector basis. A normal projector restricts to a positive multiple of the square of the covector annihilating its plane. In dot-product coordinates this covector is given by a cross product followed by the transposed Gram matrix. Keep the three-space only if the rank of those squares stays unchanged on adjoining the five restricted forms. On each original plane apply the analogous span test to the remaining outgoing normals and the five restrictions to its complement. Remove failing planes. No plane of a solution can be lost since enlarging a span cannot destroy membership.

| Round | Input orbits | Surviving orbits | Surviving planes |
|---|---:|---:|---:|
| 1 | 28 | 14 | 41,620 |
| 2 | 14 | 6 | 4,900 |
| 3 | 6 | 2 | 1,120 |
| 4 | 2 | 0 | 0 |

All tests use integer elimination. [Receipt 26](../receipts/26_extension.json) records the outgoing counts, ranks and deficiencies. The calculation allows arbitrary edge labels, matrix loops and multiplicities consistent with the two traced equations. It makes no assumption of saturation in the two-ray orbits. It applies to the five active Clifford forms and the two specified shells of **line directions**. Changing the allowed line directions or transferring one equation to a transform changes the test.

prelude
noncomputable section
namespace BranchSpan
/- A split finite algebra and its monomial coordinates give two sets of
   rows. Linearity of a test functional and an invertible change of basis
   imply that the two matrices have the same right kernel. -/
inductive Equal {A : Type} (x : A) : A → Prop where
  | refl : Equal x x

theorem trans {A : Type} {x y z : A} (h : Equal x y) (k : Equal y z) : Equal x z :=
  Equal.rec (motive := fun v _ => Equal x v) h k

theorem sym {A : Type} {x y : A} (h : Equal x y) : Equal y x :=
  Equal.rec (motive := fun v _ => Equal v x) Equal.refl h

theorem ap {A B : Type} (f : A → B) {x y : A} (h : Equal x y) : Equal (f x) (f y) :=
  Equal.rec (motive := fun v _ => Equal (f x) (f v)) Equal.refl h

structure Both (a b : Prop) : Prop where
  left : a
  right : b

variable {U V W : Type}
theorem injective {f : V → W} {g : W → V} (left : (x : V) → Equal (g (f x)) x)
    {a b : V} (h : Equal (f a) (f b)) : Equal a b :=
  trans (sym (left a)) (trans (ap g h) (left b))

theorem equal_kernels {f : V → W} {g : W → V} {coef : U → V} {values : U → W}
    {v : V} {w : W} (left : (x : V) → Equal (g (f x)) x)
    (linear : (x : U) → Equal (values x) (f (coef x))) (zero : Equal (f v) w)
    (x : U) : Both (Equal (values x) w → Equal (coef x) v)
                     (Equal (coef x) v → Equal (values x) w) :=
  Both.mk
    (fun h => injective left (trans (sym (linear x)) (trans h (sym zero))))
    (fun h => trans (linear x) (trans (ap f h) zero))

/- Each new radical extends the product of evaluation matrices. -/
theorem compose_left_inverses {f : U → V} {g : V → U} {m : V → W} {n : W → V}
    (first : (x : U) → Equal (g (f x)) x) (second : (y : V) → Equal (n (m y)) y)
    (x : U) : Equal (g (n (m (f x)))) x :=
  trans (ap g (second (f x))) (first x)

/- A swap of two orbits cannot alter the span. A label already present
   in the rest of the row family gives no new equation. -/
theorem redundant_rows {I J : Type} {r : I → U → V} {s : J → U → V} {z : V}
    (pick : J → I) (same : (j : J) → (x : U) → Equal (s j x) (r (pick j) x))
    (x : U) (h : (i : I) → Equal (r i x) z) : (j : J) → Equal (s j x) z :=
  fun j => trans (same j x) (h (pick j))

#print axioms equal_kernels
end BranchSpan

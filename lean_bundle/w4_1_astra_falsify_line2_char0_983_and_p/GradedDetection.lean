prelude
noncomputable section
namespace GradedDetection
/- Coordinate times a divided-difference determinant equals the
   coordinate of a proposed root times the determinant. Separate the
   homogeneous components without assuming a reduced quotient. -/
inductive E {A : Type} (x : A) : A → Prop where
  | refl : E x x
inductive N : Type where
  | base : N
  | next : N → N
inductive Empty : Prop
theorem trans {A : Type} {x y z : A} (h : E x y) (k : E y z) : E x z :=
  E.rec (motive := fun t _ => E x t) h k
theorem sym {A : Type} {x y : A} (h : E x y) : E y x :=
  E.rec (motive := fun t _ => E t x) E.refl h
theorem ap {A B : Type} (f : A → B) {x y : A} (h : E x y) : E (f x) (f y) :=
  E.rec (motive := fun t _ => E (f x) (f t)) E.refl h
open N
variable {V : N → Type} {z : (i : N) → V i}
    {act : (i : N) → V i → V i} {shift : (i : N) → V i → V (next i)}
structure Data (V : N → Type) (z : (i : N) → V i)
    (act : (i : N) → V i → V i) (shift : (i : N) → V i → V (next i)) : Prop where
  shiftZero : (i : N) → E (shift i (z i)) (z (next i))
  cancel : (i : N) → (x : V i) → E (act i x) (z i) → E x (z i)
structure Killed (z : (i : N) → V i) (act : (i : N) → V i → V i)
    (shift : (i : N) → V i → V (next i)) (a : (i : N) → V i) : Prop where
  low : E (act base (a base)) (z base)
  step : (i : N) → E (act (next i) (a (next i))) (shift i (a i))
variable (d : Data V z act shift) {a : (i : N) → V i}
include d
theorem raise (r : Killed z act shift a) (i : N) (h : E (a i) (z i)) :
    E (a (next i)) (z (next i)) :=
  d.cancel (next i) (a (next i))
    (trans (r.step i) (trans (ap (shift i) h) (d.shiftZero i)))
theorem vanishes (r : Killed z act shift a) (i : N) : E (a i) (z i) :=
  N.rec (motive := fun t => E (a t) (z t))
    (d.cancel base (a base) r.low) (raise d r) i
theorem detect {K : Type} (i : N) (v : V i) (l : V i → K)
    (top : E (a i) v) (nonzero : E (l v) (l (z i)) → Empty)
    (r : Killed z act shift a) : Empty :=
  nonzero (ap l (trans (sym top) (vanishes d r i)))
omit d in
theorem ruleOut {K : Type} {Point : Type} (i : N) (v : V i) (l : V i → K)
    (alpha : Point → (i : N) → V i → V i)
    (step : Point → (i : N) → V i → V (next i))
    (det : Point → (i : N) → V i)
    (data : (x : Point) → Data V z (alpha x) (step x))
    (root : Point → Prop)
    (adj : (x : Point) → root x → Killed z (alpha x) (step x) (det x))
    (top : (x : Point) → E (det x i) v) (nz : E (l v) (l (z i)) → Empty) :
    (x : Point) → root x → Empty :=
  fun x h => detect (data x) i v l (top x) nz (adj x h)
end GradedDetection


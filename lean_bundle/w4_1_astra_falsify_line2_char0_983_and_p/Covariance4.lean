prelude
noncomputable section
namespace Covariance4
/- Ten coefficient equations of the one-point stabilizer.
   Subscripts here are zero based and no integer is cancelled. -/
inductive E {A : Type} (x : A) : A → Prop where
  | refl : E x x
theorem sym {A : Type} {x y : A} (h : E x y) : E y x :=
  E.rec (motive := fun t _ => E t x) E.refl h
theorem trans {A : Type} {x y z : A} (h : E x y) (k : E y z) : E x z :=
  E.rec (motive := fun t _ => E x t) h k
theorem ap {A B : Type} (f : A → B) {x y : A} (e : E x y) : E (f x) (f y) :=
  E.rec (motive := fun t _ => E (f x) (f t)) E.refl e
variable {A : Type}
structure Group (f : A → A → A) (z : A) : Prop where
  assoc : (u v w : A) → E (f (f u v) w) (f u (f v w))
  comm : (u v : A) → E (f u v) (f v u)
  zero : (u : A) → E (f u z) u
  cancel : (u v w : A) → E (f u v) (f u w) → E v w
def dbl (f : A → A → A) (a : A) := f a a
variable {f : A → A → A} {z : A} (g : Group f z)
include g
theorem common {u v w : A} (h : E (f u v) z) (k : E (f v w) z) : E u w :=
  g.cancel v u w (trans (g.comm v u) (trans h (sym k)))
theorem twice {u v t : A} (h : E (f u t) v) (k : E (f u v) z) :
    E t (dbl f v) :=
  g.cancel u t (f v v) (trans h (sym (trans (sym (g.assoc u v v))
    (trans (ap (fun a => f a v) k) (trans (g.comm z v) (g.zero v))))))
theorem four {v2 v16 v34 v72 v73 v77 v79 v81 v85 v115 v166 v174 : A}
    (h1 : E (f v72 v174) v73)
    (h2 : E (f v72 v73) z)
    (h3 : E (f v34 v72) (f v16 v166))
    (h4 : E (f v2 (f v16 v79)) z)
    (h5 : E v115 v166)
    (h6 : E v85 v115)
    (h7 : E (f v81 v85) z)
    (h8 : E (f v79 v81) z)
    (h9 : E (f v2 v77) v34)
    (h10 : E v77 z) : E v174 (dbl f (dbl f v2)) :=
  let p := trans (common g h8 h7) (trans h6 h5)
  let q := trans (sym h9) (trans (ap (f v2) h10) (g.zero v2))
  let r := trans (ap (fun a => f a v72) (sym q)) (trans h3 (ap (f v16) (sym p)))
  let s := trans (g.assoc v2 v2 v72) (trans (ap (f v2) r) h4)
  let t := common g s h2
  trans (twice g h1 h2) (ap (dbl f) (sym t))
omit g in
theorem obstruct {one x : A} (h : E one (dbl f (dbl f x)))
    (kill : (u : A) → E (dbl f u) z) : E one z :=
  trans h (kill (dbl f x))
end Covariance4


prelude
noncomputable section
namespace EulerNonvanishing

/- Reduce signed dimensions in the three residue classes modulo 3.
   The cyclotomic evaluation gives h0 - h2 = -4 and h1 = h2 over Z.
   Thus h0 + 1 = h2 and h1 = h2 in characteristic three. -/
inductive Same {A : Type} (a : A) : A → Prop where
  | refl : Same a a
inductive Empty : Prop
variable {A : Type}
theorem trans {a b c : A} (h : Same a b) (k : Same b c) : Same a c :=
  Same.rec (motive := fun r _ => Same a r) h k
theorem sym {a b : A} (h : Same a b) : Same b a :=
  Same.rec (motive := fun r _ => Same r a) Same.refl h
theorem ap (f : A → A) {a b : A} (h : Same a b) : Same (f a) (f b) :=
  Same.rec (motive := fun r _ => Same (f a) (f r)) Same.refl h

structure ModThree (add : A → A → A) (zero one : A) : Prop where
  assoc : (x y z : A) → Same (add (add x y) z) (add x (add y z))
  comm : (x y : A) → Same (add x y) (add y x)
  unit : (x : A) → Same (add zero x) x
  triple : (x : A) → Same (add x (add x x)) zero
  distinct : Same one zero → Empty

variable {add : A → A → A} {zero one a b c : A} (L : ModThree add zero one)
include L

theorem add_one (e : Same (add a one) c) (f : Same b c) :
    Same (add (add a (add b c)) one) zero :=
  trans (L.assoc a (add b c) one)
  (trans (ap (add a) (L.comm (add b c) one))
  (trans (sym (L.assoc a one (add b c)))
  (trans (ap (fun y => add y (add b c)) e)
  (trans (ap (fun y => add c (add y c)) f) (L.triple c)))))

theorem euler_nonzero (e : Same (add a one) c) (f : Same b c)
    (vanish : Same (add a (add b c)) zero) : Empty :=
  L.distinct (trans (sym (L.unit one))
    (trans (ap (fun z => add z one) (sym vanish)) (add_one L e f)))

theorem square_survives {R : Type} {P : R} {mul : R → R → R} {J : R → Prop}
    (e : Same (add a one) c) (f : Same b c)
    (pairing : J (mul P P) → Same (add a (add b c)) zero) : J (mul P P) → Empty :=
  fun h => euler_nonzero L e f (pairing h)

#print axioms square_survives
end EulerNonvanishing

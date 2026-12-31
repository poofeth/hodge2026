prelude
noncomputable section
namespace MonodromyKernel

/- Faithfulness test on four scalar lines and the first vector of
   the standard pair. Work in the additive group of cube exponents.
   The selected characters are 4/001, 3/000, 6/012 and 4/220. -/
inductive E {A : Type} (x : A) : A → Prop where
  | refl : E x x

theorem trans {A : Type} {x y z : A} (e : E x y) (f : E y z) : E x z :=
  E.rec (motive := fun t _ => E x t) e f

theorem sym {A : Type} {x y : A} (e : E x y) : E y x :=
  E.rec (motive := fun t _ => E t x) E.refl e

theorem ap {A B : Type} (f : A → B) {x y : A} (e : E x y) : E (f x) (f y) :=
  E.rec (motive := fun t _ => E (f x) (f t)) E.refl e

inductive Line : Type where
  | plus : Line
  | minus : Line

inductive Flip : Type where
  | keep : Flip
  | swap : Flip

def plusImage (s : Flip) : Line :=
  Flip.rec (motive := fun _ => Line) Line.plus Line.minus s

def index (x : Line) : Flip :=
  Line.rec (motive := fun _ => Flip) Flip.keep Flip.swap x

theorem inverse (s : Flip) : E (index (plusImage s)) s :=
  Flip.rec (motive := fun z => E (index (plusImage z)) z) E.refl E.refl s

theorem fixes_line (s : Flip) (h : E (plusImage s) Line.plus) : E s Flip.keep :=
  trans (sym (inverse s)) (ap index h)

structure Group3 {R : Type} (add : R → R → R) (neg : R → R) (z : R) : Prop where
  unit : (x : R) → E (add z x) x
  zero : E (neg z) z
  opp : (x : R) → E (add x (neg x)) z
  cancel : (x y t : R) → E (add x t) (add y t) → E x y
  three : (x : R) → E (add (add x x) x) z

structure Trivial {R : Type} (z a b c d k : R) (s : Flip) : Prop where
  t0 : E a z
  t1 : E b z
  t2 : E c z
  t3 : E d z
  rot : E k z
  flip : E s Flip.keep

variable {R : Type} {add : R → R → R} {neg : R → R} {z : R}
         (L : Group3 add neg z)
include L

theorem twice {x : R} (h : E (add x x) z) : E x z :=
  trans (sym (L.unit x))
    (trans (ap (fun t => add t x) (sym h)) (L.three x))

theorem opposite_zero {x : R} (h : E (neg x) z) : E x z :=
  L.cancel x z (neg x)
    (trans (L.opp x) (trans (sym h) (sym (L.unit (neg x)))))

theorem remove {x y : R} (a : E x z) (b : E (add x y) z) : E y z :=
  trans (sym (L.unit y)) (trans (ap (fun t => add t y) (sym a)) b)

theorem action_faithful {a b c d k : R} {s : Flip}
    (l1 : E a z)
    (l2 : E (neg (add a (add b c))) z)
    (l3 : E (add b (neg c)) z)
    (l4 : E (add (neg (add a (add b c))) d) z)
    (line : E (plusImage s) Line.plus)
    (phase : E (add (add (neg a) (add b c)) k) z) :
    Trivial z a b c d k s :=
  let h := remove L l1 (opposite_zero L l2)
  let bc := L.cancel b c (neg c) (trans l3 (sym (L.opp c)))
  let cz := twice L (trans (ap (fun t => add t c) (sym bc)) h)
  let na := trans (ap neg l1) L.zero
  let u := trans (ap (fun t => add t (add b c)) na) (trans (L.unit _) h)
  Trivial.mk l1 (trans bc cz) cz (remove L l2 l4) (remove L u phase) (fixes_line s line)

#print axioms action_faithful
end MonodromyKernel

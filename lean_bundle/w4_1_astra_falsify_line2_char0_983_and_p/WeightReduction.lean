prelude
noncomputable section
namespace WeightReduction
/- The fourth-order slice starts with m = 2. When a pair (0,-t) is
   added at half-size m, put X = t e2, Y = e3 and T = t^3.
   Then X' = X + m T and Y = Y' + X. The invariant is written
   without subtraction or cancellation of positive integers. -/
inductive E {A : Type} (x : A) : A → Prop where
  | refl : E x x
inductive N : Type where
  | base : N
  | next : N → N
open N
theorem trans {A : Type} {x y z : A} (h : E x y) (k : E y z) : E x z :=
  E.rec (motive := fun t _ => E x t) h k
theorem sym {A : Type} {x y : A} (h : E x y) : E y x :=
  E.rec (motive := fun t _ => E t x) E.refl h
theorem ap {A B : Type} (f : A → B) {x y : A} (h : E x y) : E (f x) (f y) :=
  E.rec (motive := fun t _ => E (f x) (f t)) E.refl h
variable {A : Type}
structure Plus (f : A → A → A) (z : A) : Prop where
  assoc : (a b c : A) → E (f (f a b) c) (f a (f b c))
  comm : (a b : A) → E (f a b) (f b a)
  zero : (a : A) → E (f a z) a
def copies (f : A → A → A) (z : A) (n : N) (u : A) :=
  N.rec (motive := fun _ => A) z (fun _ v => f u v) n
def squares (f : A → A → A) (z : A) (t : A) (n : N) :=
  N.rec (motive := fun _ => A) z
    (fun j v => f v (copies f z (next j) (copies f z (next j) t))) n
variable {f : A → A → A} {z : A} (g : Plus f z)
include g
theorem exchange (a b c d : A) : E (f (f a b) (f c d)) (f (f a c) (f b d)) :=
  trans (g.assoc a b (f c d))
    (trans (ap (f a) (sym (g.assoc b c d)))
    (trans (ap (fun t => f a (f t d)) (g.comm b c))
    (trans (ap (f a) (g.assoc c b d)) (sym (g.assoc a c (f b d))))))
theorem distribute (x y : A) (n : N) :
    E (copies f z n (f x y)) (f (copies f z n x) (copies f z n y)) :=
  N.rec (motive := fun m =>
    E (copies f z m (f x y)) (f (copies f z m x) (copies f z m y)))
    (sym (g.zero z))
    (fun i r => trans (ap (f (f x y)) r)
      (exchange g x y (copies f z i x) (copies f z i y))) n
def Balance (f : A → A → A) (z s t : A) (n : N) (x y : A) :=
  E (f (f s y) (copies f z n x)) (squares f z t n)
theorem removePair (s t x y v : A) (n : N) (h : E y (f v x))
    (old : Balance f z s t n x y) :
    Balance f z s t (next n) (f x (copies f z (next n) t)) v :=
  let m := next n
  let a := copies f z m t
  let b := copies f z n x
  let eq := trans (sym (g.assoc (f s v) x b))
    (trans (ap (fun r => f r b) (g.assoc s v x))
    (trans (ap (fun r => f (f s r) b) (sym h)) old))
  trans (ap (f (f s v)) (distribute g x a m))
    (trans (sym (g.assoc (f s v) (copies f z m x) (copies f z m a)))
      (ap (fun r => f r (copies f z m a)) eq))
theorem allPairs (s t : A) (x y : N → A)
    (baseCase : Balance f z s t (next base) (x base) (y base))
    (second : (i : N) → E (x (next i)) (f (x i) (copies f z (next (next i)) t)))
    (third : (i : N) → E (y i) (f (y (next i)) (x i))) (n : N) :
    Balance f z s t (next n) (x n) (y n) :=
  N.rec (motive := fun i => Balance f z s t (next i) (x i) (y i))
    baseCase (fun i h =>
      trans (ap (fun r => f (f s (y (next i))) (copies f z (next (next i)) r)) (second i))
        (removePair g s t (x i) (y i) (y (next i)) (next i) (third i) h)) n
end WeightReduction


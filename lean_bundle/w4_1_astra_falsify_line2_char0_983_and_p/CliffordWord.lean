prelude
noncomputable section
namespace CliffordWord
/- An even word missing one coordinate has zero supertrace. The partner
   of that coordinate may itself occur in the word. No division by two. -/
inductive E {A : Type} (x : A) : A → Prop where
  | refl : E x x
theorem trans {A : Type} {x y z : A} (h : E x y) (k : E y z) : E x z :=
  E.rec (motive := fun t _ => E x t) h k
theorem sym {A : Type} {x y : A} (h : E x y) : E y x :=
  E.rec (motive := fun t _ => E t x) E.refl h
theorem ap {A B : Type} (f : A → B) {x y : A} (e : E x y) : E (f x) (f y) :=
  E.rec (motive := fun t _ => E (f x) (f t)) E.refl e

variable {A K : Type}
structure Algebra (mul add : A → A → A) (neg : A → A) (one : A)
    (tr : A → K) (sum : K → K → K) : Prop where
  assoc : (a b c : A) → E (mul (mul a b) c) (mul a (mul b c))
  signL : (x y : A) → E (mul (neg x) y) (neg (mul x y))
  signR : (x y : A) → E (mul x (neg y)) (neg (mul x y))
  twice : (x : A) → E (neg (neg x)) x
  left : (x : A) → E (mul one x) x
  right : (x : A) → E (mul x one) x
  distribute : (a b c : A) → E (mul a (add b c)) (add (mul a b) (mul a c))
  linear : (a b : A) → E (tr (add a b)) (sum (tr a) (tr b))
inductive Even (mul : A → A → A) (neg : A → A) (one a : A) : A → Prop where
  | empty : Even mul neg one a one
  | pair : (x y w : A) → E (mul a x) (neg (mul x a)) → E (mul a y) (neg (mul y a)) →
      Even mul neg one a w → Even mul neg one a (mul (mul x y) w)

variable {mul add : A → A → A} {neg : A → A} {one : A}
    {tr : A → K} {sum : K → K → K} (L : Algebra mul add neg one tr sum)
include L
theorem twoMoves (a x y : A) (p : E (mul a x) (neg (mul x a)))
    (q : E (mul a y) (neg (mul y a))) :
    E (mul a (mul x y)) (mul (mul x y) a) :=
  trans (sym (L.assoc a x y))
  (trans (ap (fun t => mul t y) p)
  (trans (L.signL (mul x a) y)
  (trans (ap neg (L.assoc x a y))
  (trans (ap (fun t => neg (mul x t)) q)
  (trans (ap neg (L.signR x (mul y a)))
  (trans (L.twice (mul x (mul y a))) (sym (L.assoc x y a))))))))

theorem combine {a x y : A} (p : E (mul a x) (mul x a))
    (q : E (mul a y) (mul y a)) : E (mul a (mul x y)) (mul (mul x y) a) :=
  trans (sym (L.assoc a x y))
  (trans (ap (fun t => mul t y) p)
  (trans (L.assoc x a y)
  (trans (ap (mul x) q) (sym (L.assoc x y a)))))

theorem evenMoves {a w : A} (ev : Even mul neg one a w) : E (mul a w) (mul w a) :=
  Even.rec (motive := fun x _ => E (mul a x) (mul x a))
    (trans (L.right a) (sym (L.left a)))
    (fun x y _ p q _ ih => combine L (twoMoves L a x y p q) ih) ev

theorem missing (a b w : A) (zero : K)
    (pairing : E (add (mul a b) (mul b a)) one)
    (ev : Even mul neg one a w)
    (cyclic : E (sum (tr (mul a (mul w b))) (tr (mul (mul w b) a))) zero) :
    E (tr w) zero :=
  let move := trans (sym (L.assoc w a b))
    (trans (ap (fun x => mul x b) (sym (evenMoves L ev))) (L.assoc a w b))
  let rotated := trans (ap (fun x => sum (tr x) (tr (mul w (mul b a)))) move)
    (ap (fun x => sum (tr (mul a (mul w b))) (tr x)) (sym (L.assoc w b a)))
  trans (ap tr (sym (L.right w)))
  (trans (ap (fun x => tr (mul w x)) (sym pairing))
  (trans (ap tr (L.distribute w (mul a b) (mul b a)))
  (trans (L.linear (mul w (mul a b)) (mul w (mul b a))) (trans rotated cyclic))))

theorem swap (l x y r : A) (zero : K) (t : A)
    (product : E (add (mul x y) (mul y x)) t)
    (vanish : E (tr (mul (mul l t) r)) zero)
    (dist : (p q : A) → E (mul (add p q) r) (add (mul p r) (mul q r))) :
    E (sum (tr (mul (mul l (mul x y)) r)) (tr (mul (mul l (mul y x)) r))) zero :=
  let a := mul x y
  let b := mul y x
  trans (sym (L.linear (mul (mul l a) r) (mul (mul l b) r)))
  (trans (ap tr (sym (dist (mul l a) (mul l b))))
  (trans (ap (fun z => tr (mul z r)) (sym (L.distribute l a b)))
  (trans (ap (fun z => tr (mul (mul l z) r)) product) vanish)))
end CliffordWord


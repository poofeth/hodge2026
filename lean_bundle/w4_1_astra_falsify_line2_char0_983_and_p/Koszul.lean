prelude
noncomputable section
namespace Koszul
/- Algebra used in the secant, tangent and correspondence blocks.
   All equalities hold over arbitrary commutative coefficient rings. -/

inductive EqR {R : Type} (a : R) : R → Prop where
  | id : EqR a a

variable {R : Type}
theorem trans {x y z : R} (u : EqR x y) (v : EqR y z) : EqR x z :=
  EqR.rec (motive := fun t _ => EqR x t) u v
theorem sym {x y : R} (u : EqR x y) : EqR y x :=
  EqR.rec (motive := fun t _ => EqR t x) EqR.id u
theorem ap (f : R → R) {x y : R} (u : EqR x y) : EqR (f x) (f y) :=
  EqR.rec (motive := fun t _ => EqR (f x) (f t)) EqR.id u
theorem pair (f : R → R → R) {x y z w : R} (u : EqR x y) (v : EqR z w) :
    EqR (f x z) (f y w) := trans (ap (fun t => f t z) u) (ap (f y) v)

structure RingLaws (mul add sub : R → R → R) : Prop where
  assoc : (x y z : R) → EqR (mul (mul x y) z) (mul x (mul y z))
  comm : (x y : R) → EqR (mul x y) (mul y x)
  plus : (x y z : R) → EqR (mul x (add y z)) (add (mul x y) (mul x z))
  minus : (x y z : R) → EqR (mul x (sub y z)) (sub (mul x y) (mul x z))
  diffAdd : (x y z w : R) → EqR (sub (add x y) (add z w)) (add (sub x z) (sub y w))
  chain : (x y z : R) → EqR (add (sub x y) (sub y z)) (sub x z)
  skew : (x y z : R) → EqR (add (add x z) (sub y z)) (add x y)

variable {mul add sub : R → R → R} (L : RingLaws mul add sub)
include L

theorem cross (x y z : R) : EqR (mul x (mul y z)) (mul y (mul x z)) :=
  trans (sym (L.assoc x y z)) (trans (ap (fun w => mul w z) (L.comm x y)) (L.assoc y x z))

theorem mixed (x y z w : R) :
    EqR (mul (mul x y) (mul z w)) (mul (mul x z) (mul y w)) :=
  trans (L.assoc x y (mul z w))
    (trans (ap (mul x) (cross L y z w)) (sym (L.assoc x z (mul y w))))

theorem expand (x y a b : R) :
    EqR (mul (sub x y) (add a b))
      (add (sub (mul x a) (mul y a)) (sub (mul x b) (mul y b))) :=
  trans (L.comm (sub x y) (add a b))
  (trans (L.minus (add a b) x y)
  (trans (pair sub (L.comm (add a b) x) (L.comm (add a b) y))
  (trans (pair sub (L.plus x a b) (L.plus y a b))
         (L.diffAdd _ _ _ _))))

theorem conjugates (x y : R) :
    EqR (mul (sub x y) (add x y)) (sub (mul x x) (mul y y)) :=
  trans (expand L x y x y)
    (trans (ap (fun t => add (sub (mul x x) t) (sub (mul x y) (mul y y))) (L.comm y x))
      (L.chain _ _ _))

def cube (m : R → R → R) (x : R) := m x (m x x)
def quotient (m a : R → R → R) (x y : R) := a (m x x) (a (m x y) (m y y))

theorem telescoping (x y a b : R) (h : EqR (mul y a) (mul x b)) :
    EqR (mul (sub x y) (add a b)) (sub (mul x a) (mul y b)) :=
  trans (expand L x y a b)
    (trans (ap (fun t => add (sub (mul x a) t) (sub (mul x b) (mul y b))) h)
      (L.chain _ _ _))

theorem cube_split (x y : R) :
    EqR (mul (sub x y) (quotient mul add x y)) (sub (cube mul x) (cube mul y)) :=
  let e : EqR (mul y (mul x x)) (mul x (mul x y)) :=
    trans (cross L y x x) (ap (mul x) (L.comm y x))
  let h : EqR (sub (mul x (add (mul x y) (mul y y))) (mul y (add (mul x y) (mul y y))))
              (sub (mul x (mul x y)) (cube mul y)) :=
    trans (pair sub (L.plus x _ _) (L.plus y _ _))
      (trans (L.diffAdd _ _ _ _)
        (trans (ap (fun t => add (sub (mul x (mul x y)) t) (sub (mul x (mul y y)) (cube mul y)))
            (cross L y x y)) (L.chain _ _ _)))
  trans (expand L x y (mul x x) (add (mul x y) (mul y y)))
    (trans (pair add (ap (sub (cube mul x)) e) h) (L.chain _ _ _))

theorem cube_product (x y : R) : EqR (cube mul (mul x y)) (mul (cube mul x) (cube mul y)) :=
  trans (ap (mul (mul x y)) (mixed L x y x y)) (mixed L x y _ _)

theorem secant_link (x y c k : R) (branch : EqR (cube mul c) k) :
    EqR (mul (sub x (mul c y)) (quotient mul add x (mul c y)))
        (sub (cube mul x) (mul k (cube mul y))) :=
  trans (cube_split L x (mul c y))
    (ap (sub (cube mul x)) (trans (cube_product L c y) (ap (fun r => mul r (cube mul y)) branch)))

/- An elementary alternating change of the complementary generators. -/
theorem shearing (x y u v h : R) :
    EqR (add (mul x (add u (mul h y))) (mul y (sub v (mul h x))))
        (add (mul x u) (mul y v)) :=
  let e : EqR (mul x (mul h y)) (mul y (mul h x)) :=
    trans (cross L x h y) (trans (ap (mul h) (L.comm x y)) (cross L h y x))
  trans (pair add (L.plus x _ _) (L.minus y _ _))
    (trans (ap (fun z => add (add (mul x u) z) (sub (mul y v) (mul y (mul h x)))) e)
        (L.skew _ _ _))

#print axioms secant_link
#print axioms shearing
end Koszul

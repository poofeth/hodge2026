prelude
noncomputable section
namespace CubicExchange
/- Work modulo the common lower-degree ideal. The independent degree-six
   monomials are U^2, UV, V^2. A new cubic pair is aU+bV, cU+dV. -/

inductive E {A : Type} (x : A) : A → Prop where
  | refl : E x x
inductive Void : Prop
theorem absurd {P : Prop} (h : Void) : P := Void.rec (motive := fun _ => P) h
inductive Or (P Q : Prop) : Prop where
  | left : P → Or P Q
  | right : Q → Or P Q
structure Triple (P Q R : Prop) : Prop where
  first : P
  second : Q
  third : R

variable {K V : Type} {add mul : K → K → K} {z o : K}
theorem trans {A : Type} {x y a : A} (h : E x y) (l : E y a) : E x a :=
  E.rec (motive := fun t _ => E x t) h l
theorem sym {A : Type} {x y : A} (h : E x y) : E y x :=
  E.rec (motive := fun t _ => E t x) E.refl h
theorem ap {A B : Type} (f : A → B) {x y : A} (h : E x y) : E (f x) (f y) :=
  E.rec (motive := fun t _ => E (f x) (f t)) E.refl h

structure Domain (add mul : K → K → K) (z o : K) : Prop where
  nozero : (x y : K) → E (mul x y) z → Or (E x z) (E y z)
  zeroL : (x : K) → E (mul z x) z
  zeroR : (x : K) → E (mul x z) z
  unitL : (x : K) → E (add z x) x
  unitR : (x : K) → E (add x z) x
  sep : E z o → Void

variable (L : Domain add mul z o)
include L
theorem leftUnit {a b : K} (h : E (add a b) o) (u : E a z) : E b o :=
  trans (sym (L.unitL b)) (trans (ap (fun t => add t b) (sym u)) h)

theorem rightUnit {a b : K} (h : E (add a b) o) (v : E b z) : E a o :=
  trans (sym (L.unitR a)) (trans (ap (add a) (sym v)) h)

theorem either_pair {a b c d : K}
    (h : E (mul a c) z) (g : E (mul b d) z)
    (f : E (add (mul a d) (mul b c)) o) :
    Or (Triple (E b z) (E c z) (E (mul a d) o))
       (Triple (E a z) (E d z) (E (mul b c) o)) :=
  Or.rec
    (fun az =>
      let bc := leftUnit L f (trans (ap (fun t => mul t d) az) (L.zeroL d))
      Or.rec
        (fun bz => absurd (L.sep (trans (sym (L.zeroL c))
          (trans (ap (fun t => mul t c) (sym bz)) bc))))
        (fun dz => Or.right (Triple.mk az dz bc))
        (L.nozero b d g))
    (fun cz =>
      let ad := rightUnit L f (trans (ap (mul b) cz) (L.zeroR b))
      Or.rec
        (fun bz => Or.left (Triple.mk bz cz ad))
        (fun dz => absurd (L.sep (trans (sym (L.zeroR a))
          (trans (ap (mul a) (sym dz)) ad))))
        (L.nozero b d g))
    (L.nozero a c h)

theorem cubic_exchange {basis : K → K → K → V} {a b c d : K}
    (independent : (x y w : K) → E (basis x y w) (basis z o z) →
      Triple (E x z) (E y o) (E w z))
    (product : E (basis (mul a c) (add (mul a d) (mul b c)) (mul b d)) (basis z o z)) :
    Or (Triple (E b z) (E c z) (E (mul a d) o))
       (Triple (E a z) (E d z) (E (mul b c) o)) :=
  let h := independent _ _ _ product
  either_pair L h.first h.third h.second

#print axioms cubic_exchange
end CubicExchange

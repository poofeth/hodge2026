prelude
noncomputable section
namespace PencilWitness
/- The even projection of the unit-parameter cubic has relations
   3 a_i^3 + abc. A functional scaled to value 9 on (abc)^2 separates
   it from the homogeneous span. Exponents are used only up to six. -/
inductive E {A : Type} (x : A) : A → Prop where
  | refl : E x x
inductive Empty : Prop where

theorem trans {A : Type} {x y z : A} (h : E x y) (k : E y z) : E x z :=
  E.rec (motive := fun t _ => E x t) h k
theorem sym {A : Type} {x y : A} (h : E x y) : E y x :=
  E.rec (motive := fun t _ => E t x) E.refl h
theorem ap {A B : Type} (f : A → B) {x y : A} (e : E x y) : E (f x) (f y) :=
  E.rec (motive := fun t _ => E (f x) (f t)) E.refl e

inductive Ex : Type where
  | e0 | e1 | e2 | e3 | e4 | e5 | e6
inductive Res : Type where
  | r0 | r1 | r2
inductive Axis : Type where
  | a | b | c
inductive Mon : Type where
  | aaa | aab | aac | abb | abc | acc | bbb | bbc | bcc | ccc
open Ex Res Axis Mon
def bump : Ex → Ex :=
  Ex.rec (motive := fun _ => Ex) e1 e2 e3 e4 e5 e6 e6
def cube (v : Ex) := bump (bump (bump v))
def residue : Ex → Res :=
  Ex.rec (motive := fun _ => Res) r0 r1 r2 r0 r1 r2 r0
variable {R : Type}
def evaluate (m : Mon) (f : Ex → Ex → Ex → R) :=
  Mon.rec (motive := fun _ => R)
    (f e3 e0 e0) (f e2 e1 e0) (f e2 e0 e1) (f e1 e2 e0) (f e1 e1 e1)
    (f e1 e0 e2) (f e0 e3 e0) (f e0 e2 e1) (f e0 e1 e2) (f e0 e0 e3) m
def three (add : R → R → R) (x : R) := add x (add x x)
def nine (add : R → R → R) (x : R) := three add (three add x)
def weight (add : R → R → R) (neg : R → R) (z u : R) (i j k : Ex) :=
  let pick := fun x y v => Res.rec (motive := fun _ => R) x y v (residue k)
  let mid := fun x y v => Res.rec (motive := fun _ => R) x y v (residue j)
  Res.rec (motive := fun _ => R)
    (mid (pick u z z) z z)
    (mid z (pick z (neg (three add u)) z) z)
    (mid z z (pick z z (nine add u))) (residue i)

def test (add : R → R → R) (neg : R → R) (z u : R) (d : Axis) (m : Mon) :=
  let w := weight add neg z u
  let v := evaluate m (fun i j k =>
    Axis.rec (motive := fun _ => R) (w (cube i) j k) (w i (cube j) k) (w i j (cube k)) d)
  add (three add v) (evaluate m (fun i j k => w (bump i) (bump j) (bump k)))

structure Laws (add : R → R → R) (neg : R → R) (z : R) : Prop where
  zero : E (add z z) z
  anti : (x y : R) → E (add (neg x) (neg y)) (neg (add x y))
  right : (x : R) → E (add x (neg x)) z
  left : (x : R) → E (add (neg x) x) z

variable {add : R → R → R} {neg : R → R} {z : R} (L : Laws add neg z)
include L
theorem mixed : E (add (three add z) z) z :=
  let a := trans (ap (add z) L.zero) L.zero
  trans (ap (fun t => add t z) a) L.zero
theorem central (u : R) : E (add (three add (neg (three add u))) (nine add u)) z :=
  let v := three add u
  let h := trans (ap (add (neg v)) (L.anti v v)) (L.anti v (add v v))
  trans (ap (fun t => add t (nine add u)) h) (L.left (nine add u))
theorem annihilation (u : R) : (d : Axis) → (m : Mon) → E (test add neg z u d m) z :=
  let p := L.right (three add u)
  let q := mixed L
  let r := central L u
  Axis.rec (motive := fun d => (m : Mon) → E (test add neg z u d m) z)
    (Mon.rec (motive := fun m => E (test add neg z u a m) z) p q q q r q p q q p)
    (Mon.rec (motive := fun m => E (test add neg z u b m) z) p q q q r q p q q p)
    (Mon.rec (motive := fun m => E (test add neg z u c m) z) p q q q r q p q q p)

inductive Span {P : Type} (g : Axis → Mon → P) (join : P → P → P)
    (times : R → P → P) : P → Prop where
  | basis : (d : Axis) → (m : Mon) → Span g join times (g d m)
  | plus : {x y : P} → Span g join times x → Span g join times y → Span g join times (join x y)
  | scale : (v : R) → {x : P} → Span g join times x → Span g join times (times v x)

variable {P : Type} {g : Axis → Mon → P} {join : P → P → P} {times : R → P → P}
    (w : P → R) (u : R)
    (onVectors : (i : Axis) → (m : Mon) → E (w (g i m)) (test add neg z u i m))
    (linear : (x y : P) → E (w (join x y)) (add (w x) (w y)))
    (scales : (r : R) → (x : P) → E (w x) z → E (w (times r x)) z)
include onVectors linear scales
theorem killed (x : P) (h : Span g join times x) : E (w x) z :=
  Span.rec (motive := fun y _ => E (w y) z)
    (fun i m => trans (onVectors i m) (annihilation L u i m))
    (fun {a b} _ _ e f => trans (linear a b)
      (trans (ap (fun t => add t (w b)) e) (trans (ap (add z) f) L.zero)))
    (fun r {_} _ e => scales r _ e) h

theorem survives (T : P) (normal : E (w T) (weight add neg z u e2 e2 e2))
    (nz : E (nine add u) z → Empty) (h : Span g join times T) : Empty :=
  nz (trans (sym normal) (killed L w u onVectors linear scales T h))

end PencilWitness


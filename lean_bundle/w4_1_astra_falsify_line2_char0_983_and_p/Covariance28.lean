prelude
noncomputable section
namespace Covariance28
/- A short proof using a subset of the 128 linear constraints. Coordinates
   start at 1 here. The q coordinates carry a minus sign. No cancellation
   of 2 occurs. Both possible two-torsion errors are retained. -/
inductive E {A : Type} (x : A) : A → Prop where
  | refl : E x x
theorem trans {A : Type} {x y z : A} (h : E x y) (k : E y z) : E x z :=
  E.rec (motive := fun t _ => E x t) h k
theorem sym {A : Type} {x y : A} (h : E x y) : E y x :=
  E.rec (motive := fun t _ => E t x) E.refl h
theorem ap {A B : Type} (f : A → B) {x y : A} (e : E x y) : E (f x) (f y) :=
  E.rec (motive := fun t _ => E (f x) (f t)) E.refl e
variable {A : Type}
theorem both (f : A → A → A) {a b c d : A} (h : E a b) (k : E c d) :
    E (f a c) (f b d) :=
  trans (ap (fun x => f x c) h) (ap (f b) k)

structure Plus (add : A → A → A) (z : A) : Prop where
  assoc : (x y t : A) → E (add (add x y) t) (add x (add y t))
  comm : (x y : A) → E (add x y) (add y x)
  right : (x : A) → E (add x z) x

def two (f : A → A → A) (a : A) := f a a
def four (f : A → A → A) (a : A) := two f (two f a)
def packed (f : A → A → A) (a b c d e g h : A) :=
  f (f (f a b) (f c d)) (f (f e g) h)
def twentyEight (f : A → A → A) (a : A) :=
  let t := four f a
  packed f t t t t t t t

variable {add : A → A → A} {z : A} (L : Plus add z)
include L
theorem torsion {x y u v t : A} (a : E x y) (b : E y (add t u))
    (c : E u v) (d : E (add u v) z) :
    E (add x y) (two add t) :=
  let k := trans (both add E.refl c) d
  let swap := trans (sym (L.assoc u t u))
    (trans (ap (fun w => add w u) (L.comm u t)) (L.assoc t u u))
  trans (both add (trans a b) b)
  (trans (L.assoc t u (add t u))
  (trans (ap (add t) swap)
  (trans (sym (L.assoc t t (add u u)))
  (trans (ap (add (add t t)) k) (L.right (add t t))))))

def block (f : A → A → A) (x y u v : A) := f (f x y) (f u v)
omit L in
theorem doublePair {x y u v t : A} (a : E x t) (b : E y t) (c : E u t) (d : E v t) :
    E (block add x y u v) (four add t) :=
  both add (both add a b) (both add c d)

-- hN is row N of the stabilizer and contraction matrix, counted from zero.
theorem obstruction
    (p1 q2 p3 p4 p5 q7 p8 q9 p11 p13 q14 p15 q16 q17 p18 p21 p22 p23 p24 q26
     p28 q29 q30 p32 q34 q35 p36 : A)
    (h0 : E q2 (add q9 p13)) (h4 : E q2 (add p3 p5))
    (h6 : E p5 p3) (h10 : E p4 p3) (h12 : E q7 (add p3 p5))
    (h28 : E p8 (add (add p11 p15) q34))
    (h32 : E q17 q9) (h34 : E q9 p13)
    (h35 : E p21 (add (add q9 q17) p22))
    (h44 : E p24 p11) (h46 : E p15 p11)
    (h47 : E q26 (add p11 p24))
    (h61 : E q14 p13) (h70 : E q16 p15) (h78 : E p18 q17)
    (h84 : E p22 p23) (h86 : E (add p22 p23) z)
    (h91 : E q30 p24) (h109 : E q34 q29) (h111 : E (add q34 q29) z)
    (h120 : E p1 p21) (h121 : E q26 q2)
    (h123 : E p28 p4) (h124 : E p32 p5)
    (h126 : E q35 q7) (h127 : E p36 p8) :
    E (packed add (add p1 p21) (add p36 p8) (add q2 q7) (add q26 q35)
      (block add p4 p5 p28 p32) (block add p13 q14 q17 p18)
      (block add p15 q16 p24 q30)) (twentyEight add p3) :=
  let a := trans h4 (both add E.refl h6)
  let b := trans h12 (both add E.refl h6)
  let c := trans (sym h0) a
  let d := trans (sym h47) (trans h121 a)
  let r := trans (both add E.refl (trans h32 h34)) c
  let s := trans (both add E.refl (trans h46 (sym h44))) d
  let first := trans (torsion L h120 h35 h84 h86) (ap (two add) r)
  let second := trans (torsion L h127 h28 h109 h111) (ap (two add) s)
  let third := both add a b
  let fourth := both add (trans h121 a) (trans h126 b)
  let fifth := doublePair (add := add) h10 h6 (trans h123 h10) (trans h124 h6)
  let sixth := trans (doublePair (add := add) E.refl h61 (trans h32 h34)
    (trans h78 (trans h32 h34)))
    (ap (two add) (trans (both add (sym h34) E.refl) c))
  let seventh := trans (doublePair (add := add) h46 (trans h70 h46) h44 (trans h91 h44))
    (ap (two add) (trans (both add E.refl (sym h44)) d))
  both add (both add (both add first second) (both add third fourth))
    (both add (both add fifth sixth) seventh)

omit L in
theorem nonunit {volume unit x : A} (norm : E volume unit)
    (factor : E volume (twentyEight add x))
    (kill : (a : A) → E (twentyEight add a) z) : E unit z :=
  trans (sym norm) (trans factor (kill x))
end Covariance28


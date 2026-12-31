prelude
noncomputable section
namespace PresentationReturn
inductive E {A : Type} (x : A) : A → Prop where
  | refl : E x x
theorem sym {A : Type} {x y : A} (h : E x y) : E y x :=
  E.rec (motive := fun t _ => E t x) E.refl h
theorem trans {A : Type} {x y z : A} (h : E x y) (k : E y z) : E x z :=
  E.rec (motive := fun t _ => E x t) h k
theorem ap {A B : Type} (f : A → B) {x y : A} (h : E x y) : E (f x) (f y) :=
  E.rec (motive := fun t _ => E (f x) (f t)) E.refl h

/- P is the submaximal degree. The test forms factor through one more
   entry degree and the remainder of the complementary degree. -/
variable {P A B T K : Type}
def Tests (prod : P → A → T) (tangent : T → Prop) (u : P) :=
  (a : A) → tangent (prod u a)
structure Readout (prod : P → A → T) (pair : T → B → K)
    (value : P → A → B → K) (z : K) (quartic : P → Prop)
    (tangent : T → Prop) : Prop where
  includeProduct : (x : P) → quartic x → (a : A) → tangent (prod x a)
  assoc : (x : P) → (a : A) → (b : B) → E (value x a b) (pair (prod x a) b)
  top : (y : T) → tangent y → (b : B) → E (pair y b) z
  perfect : (x : P) → ((a : A) → (b : B) → E (value x a b) z) → quartic x
variable {prod : P → A → T}
theorem inverse {pair : T → B → K} {value : P → A → B → K}
    {z : K} {q : P → Prop} {t : T → Prop}
    (s : Readout prod pair value z q t)
    (x : P) (h : Tests prod t x) : q x :=
  s.perfect x (fun a b => trans (s.assoc x a b) (s.top (prod x a) (h a) b))
theorem recovery {B' K' : Type} {pair : T → B → K} {value : P → A → B → K}
    {pair' : T → B' → K'} {value' : P → A → B' → K'}
    {z : K} {z' : K'} {q q' : P → Prop} {t t' : T → Prop}
    (s : Readout prod pair value z q t) (r : Readout prod pair' value' z' q' t')
    (same : (y : T) → t y → t' y) (x : P) (h : q x) : q' x :=
  inverse r x (fun a => same (prod x a) (s.includeProduct x h a))

/- Coordinate rescaling in the proof for the Grassmannian.
   Keep the common row and use the ratios on all other indices.
   The diagonal values in this factorization can be chosen freely. -/
structure Units (op : A → A → A) (inv : A → A) (one : A) : Prop where
  assoc : (x y z : A) → E (op (op x y) z) (op x (op y z))
  comm : (x y : A) → E (op x y) (op y x)
  unit : (x : A) → E (op x one) x
  invert : (x : A) → E (op x (inv x)) one
variable {op : A → A → A} {inv : A → A} {one : A} (g : Units op inv one)
include g
theorem undo (x y : A) : E (op (op x y) (inv y)) x :=
  trans (g.assoc x y (inv y)) (trans (ap (op x) (g.invert y)) (g.unit x))
theorem scale {J : Type} (p r : J → A)
    (cross : (i j : J) → E (op (r i) (p j)) (op (r j) (p i)))
    (k i : J) : E (r i) (op (op (r k) (inv (p k))) (p i)) :=
  trans (sym (undo g (r i) (p k)))
    (trans (ap (fun x => op x (inv (p k))) (cross i k))
    (trans (g.assoc (r k) (p i) (inv (p k)))
    (trans (ap (op (r k)) (g.comm (p i) (inv (p k))))
      (sym (g.assoc (r k) (inv (p k)) (p i))))))
theorem factor {J : Type} (p r : J → A)
    (cross : (i j : J) → E (op (r i) (p j)) (op (r j) (p i)))
    (k i j : J) :
    E (op (r i) (p j)) (op (op (r k) (inv (p k))) (op (p i) (p j))) :=
  trans (ap (fun x => op x (p j)) (scale g p r cross k i))
    (g.assoc (op (r k) (inv (p k))) (p i) (p j))
theorem anchor (c a : A) : E (op c (op (inv c) a)) a :=
  trans (sym (g.assoc c (inv c) a))
    (trans (ap (fun x => op x a) (g.invert c)) (trans (g.comm one a) (g.unit a)))
omit g in
theorem pullback {M D : Type} (delta : M → D) (second : D → M)
    (multiply : M → M) (action : M → M) (dual : D → D)
    (cancel : (x y : M) → E (multiply x) (multiply y) → E x y)
    (square : (x : M) → E (second (delta x)) (multiply x))
    (cov : (u : D) → E (second (dual u)) (action (second u)))
    (linear : (x : M) → E (action (multiply x)) (multiply (action x)))
    (x y : M) (h : E (delta y) (dual (delta x))) : E y (action x) :=
  cancel y (action x) (trans (sym (square y))
    (trans (ap second h) (trans (cov (delta x))
      (trans (ap action (square x)) (linear x)))))
end PresentationReturn


prelude
noncomputable section
namespace EulerDescent
/- On degree r use (-1)^r times Euler contraction. It commutes with
   exterior multiplication by h since the Euler relation is zero.
   Its value on even degrees is the original contraction. -/
inductive E {A : Type} (x : A) : A → Prop where
  | refl : E x x
inductive Has {A : Type} (p : A → Prop) : Prop where
  | intro : (x : A) → p x → Has p
theorem sym {A : Type} {x y : A} (h : E x y) : E y x :=
  E.rec (motive := fun t _ => E t x) E.refl h
theorem trans {A : Type} {x y z : A} (h : E x y) (g : E y z) : E x z :=
  E.rec (motive := fun t _ => E x t) h g
theorem ap {A B : Type} (f : A → B) {x y : A} (e : E x y) : E (f x) (f y) :=
  E.rec (motive := fun t _ => E (f x) (f t)) E.refl e
def Split {A U V : Type} (add : A → A → A) (d : U → A) (i : V → A) (x : A) :=
  Has (fun u => Has (fun v => E x (add (d u) (i v))))

structure Grid {A U V B C : Type} (a : A → A → A) (b : B → B → B)
    (d : U → A) (i : V → A) (t : C → B) (k : U → B)
    (j : A → U) (f : B → U) : Prop where
  -- Additivity of j, j squared zero, and commutation, in two equalities.
  zero : (x : A) → (v : V) → E (j (a x (i v))) (j x)
  comm : (u : U) → E (j (d u)) (f (k u))
  exact : (x y : B) → E (f x) (f y) → Has (fun z => E x (b (t z) y))

theorem step {A U V B C : Type} {a : A → A → A} {b : B → B → B}
    {d : U → A} {i : V → A} {t : C → B} {k : U → B}
    {j : A → U} {f : B → U}
    (g : Grid a b d i t k j f)
    {x : A} {y : B} (h : E (j x) (f y)) (s : Split a d i x) :
    Split b t k y :=
  Has.rec (motive := fun _ => Split b t k y)
    (fun u p => Has.rec (motive := fun _ => Split b t k y)
      (fun v e =>
        let r := trans (sym h) (trans (ap j e) (trans (g.zero (d u) v) (g.comm u)))
        Has.rec (motive := fun _ => Split b t k y)
          (fun z q => Has.intro z (Has.intro u q)) (g.exact y (k u) r)) p) s

variable {X6 X5 X4 X3 X2 X1 X0 Top Bot : Type}
    {a6 : X6 → X6 → X6} {a4 : X4 → X4 → X4}
    {a2 : X2 → X2 → X2} {a0 : X0 → X0 → X0}
    {d6 : X5 → X6} {i6 : Top → X6} {d4 : X3 → X4} {i4 : X5 → X4}
    {d2 : X1 → X2} {i2 : X3 → X2} {d0 : Bot → X0} {i0 : X1 → X0}
    {j6 : X6 → X5} {f4 : X4 → X5} {j4 : X4 → X3} {f2 : X2 → X3}
    {j2 : X2 → X1} {f0 : X0 → X1}
    {p6 : X6} {p4 : X4} {p2 : X2} {p0 : X0}

theorem descend (g6 : Grid a6 a4 d6 i6 d4 i4 j6 f4)
    (g4 : Grid a4 a2 d4 i4 d2 i2 j4 f2)
    (g2 : Grid a2 a0 d2 i2 d0 i0 j2 f0)
    (h6 : E (j6 p6) (f4 p4)) (h4 : E (j4 p4) (f2 p2))
    (h2 : E (j2 p2) (f0 p0)) (s : Split a6 d6 i6 p6) : Split a0 d0 i0 p0 :=
  step g2 h2 (step g4 h4 (step g6 h6 s))

theorem detect {K : Type} (g6 : Grid a6 a4 d6 i6 d4 i4 j6 f4)
    (g4 : Grid a4 a2 d4 i4 d2 i2 j4 f2)
    (g2 : Grid a2 a0 d2 i2 d0 i0 j2 f0)
    (h6 : E (j6 p6) (f4 p4)) (h4 : E (j4 p4) (f2 p2)) (h2 : E (j2 p2) (f0 p0))
    (ev : X0 → K) (z : K) (unit : (x : X6) → (v : Top) → E x (a6 x (i6 v)))
    (kills : (b : Bot) → (u : X1) → E (ev (a0 (d0 b) (i0 u))) z)
    (top : Top) (member : Has (fun x => E p6 (d6 x))) : E (ev p0) z :=
  let s := Has.rec (motive := fun _ => Split a6 d6 i6 p6)
    (fun x e => Has.intro x (Has.intro top (trans e (unit (d6 x) top)))) member
  Has.rec (motive := fun _ => E (ev p0) z)
    (fun b t => Has.rec (motive := fun _ => E (ev p0) z)
      (fun u e => trans (ap ev e) (kills b u)) t)
    (descend g6 g4 g2 h6 h4 h2 s)

-- Apply the same diagram upwards with the roles of the two differentials exchanged.
theorem compare (g0 : Grid a0 a2 i0 d0 i2 d2 f0 j2)
    (g2 : Grid a2 a4 i2 d2 i4 d4 f2 j4)
    (g4 : Grid a4 a6 i4 d4 i6 d6 f4 j6)
    (h6 : E (j6 p6) (f4 p4)) (h4 : E (j4 p4) (f2 p2)) (h2 : E (j2 p2) (f0 p0))
    (s : Split a0 i0 d0 p0)
    (last : (v : Top) → (x : X6) → E (a6 (i6 v) x) x) :
    Has (fun u => E p6 (d6 u)) :=
  let r := descend g0 g2 g4 (sym h2) (sym h4) (sym h6) s
  Has.rec (motive := fun _ => Has (fun u => E p6 (d6 u)))
    (fun v t => Has.rec (motive := fun _ => Has (fun u => E p6 (d6 u)))
      (fun u e => Has.intro u (trans e (last v (d6 u)))) t) r
end EulerDescent


prelude
noncomputable section
namespace ColonDuality

inductive Same {R : Type} (x : R) : R → Prop where
  | id : Same x x

theorem transport {R : Type} (F : R → Prop) {x y : R}
    (h : Same x y) (u : F x) : F y :=
  Same.rec (motive := fun v _ => F v) u h

inductive Void : Prop

/- Elements built by ideal operations on the signed Pfaffians. -/
inductive Span {R : Type} (add mul : R → R → R) (zero : R) (gen : R → Prop) : R → Prop where
  | base : Span add mul zero gen zero
  | atom {x : R} : gen x → Span add mul zero gen x
  | sum {x y : R} : Span add mul zero gen x → Span add mul zero gen y →
        Span add mul zero gen (add x y)
  | scale (a : R) {x : R} : Span add mul zero gen x → Span add mul zero gen (mul a x)

variable {R : Type} {add mul : R → R → R} {zero P : R} {gen J : R → Prop}

structure Rules (add mul : R → R → R) (zero : R) (J : R → Prop) : Prop where
  assoc : (x y z : R) → Same (mul x (mul y z)) (mul (mul x y) z)
  dist : (x y z : R) → Same (add (mul x z) (mul y z)) (mul (add x y) z)
  zeroMul : (x : R) → Same zero (mul zero x)
  containsZero : J zero
  addition : {x y : R} → J x → J y → J (add x y)
  multiple : (a : R) → {x : R} → J x → J (mul a x)

variable (L : Rules add mul zero J)
include L

theorem mulLift (a : R) {x : R} (hx : J (mul x P)) : J (mul (mul a x) P) :=
  transport J (L.assoc a x P) (L.multiple a hx)

theorem addLift {x y : R} (hx : J (mul x P)) (hy : J (mul y P)) :
    J (mul (add x y) P) :=
  transport J (L.dist x y P) (L.addition hx hy)

theorem ideal_kills (test : (x : R) → gen x → J (mul x P))
    {x : R} (h : Span add mul zero gen x) : J (mul x P) :=
  Span.rec (motive := fun y _ => J (mul y P))
    (transport J (L.zeroMul P) L.containsZero)
    (fun {y} hy => test y hy)
    (fun {_ _} _ _ hx hy => addLift L hx hy)
    (fun a {_} _ hx => mulLift L a hx) h

/- Every nonzero principal ideal of an Artinian local Gorenstein
   quotient contains the socle. Here P has socle degree in the quotient.
   This dichotomy is the precise commutative algebra input. -/
inductive Alternative (add mul : R → R → R) (I : R → Prop) (P x : R) : Prop where
  | member : I x → Alternative add mul I P x
  | reaches (a w : R) : I w → Same (add (mul a x) w) P → Alternative add mul I P x

theorem colon_subset {I : R → Prop}
    (ann : (w : R) → I w → J (mul w P)) (nonzero : J (mul P P) → Void)
    {x : R} (step : Alternative add mul I P x) (hx : J (mul x P)) : I x :=
  Alternative.rec (motive := fun _ => I x)
    (fun h => h)
    (fun a w hw eq =>
      Void.rec (motive := fun _ => I x)
        (nonzero (transport (fun v => J (mul v P)) eq (addLift L (mulLift L a hx) (ann w hw))))) step

structure Equivalent (p q : Prop) : Prop where
  forward : p → q
  backward : q → p

theorem colon_equals_span
    (test : (y : R) → gen y → J (mul y P))
    (nonzero : J (mul P P) → Void)
    (dual : (x : R) → Alternative add mul (Span add mul zero gen) P x)
    (x : R) : Equivalent (J (mul x P)) (Span add mul zero gen x) :=
  Equivalent.mk (colon_subset L (fun _ h => ideal_kills L test h) nonzero (dual x))
    (ideal_kills L test)

#print axioms colon_equals_span
end ColonDuality

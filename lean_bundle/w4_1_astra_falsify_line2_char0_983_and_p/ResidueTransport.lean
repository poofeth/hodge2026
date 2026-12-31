prelude
noncomputable section
namespace ResidueTransport

/- Differentiate a normalized socle functional on a fixed argument.
   The homogeneous piece is the sum of the gradient ideal and one
   Hessian line. Then contract the differentiated numerator equation.
   The types abstract graded pieces, so no polynomials are imported. -/

inductive EqR {A : Type} (x : A) : A → Prop where
  | refl : EqR x x
variable {K S V W T : Type}

theorem trans {A : Type} {x y z : A} (h : EqR x y) (k : EqR y z) : EqR x z :=
  EqR.rec (motive := fun v _ => EqR x v) h k

theorem sym {A : Type} {x y : A} (h : EqR x y) : EqR y x :=
  EqR.rec (motive := fun v _ => EqR v x) EqR.refl h

theorem ap {A B : Type} (f : A → B) {x y : A} (e : EqR x y) : EqR (f x) (f y) :=
  EqR.rec (motive := fun v _ => EqR (f x) (f v)) EqR.refl e

theorem pair {A : Type} (f : A → A → A) {x y z w : A}
    (a : EqR x y) (b : EqR z w) : EqR (f x z) (f y w) :=
  trans (ap (fun u => f u z) a) (ap (f y) b)

structure Scalar (add : K → K → K) (neg : K → K) (zero : K) : Prop where
  assoc : (x y z : K) → EqR (add (add x y) z) (add x (add y z))
  comm : (x y : K) → EqR (add x y) (add y x)
  opposite : (x : K) → EqR (add (neg x) x) zero
  identity : (x : K) → EqR (add zero x) x

structure Linear (join : S → S → S) (scale : K → S → S)
    (add mul : K → K → K) (f : S → K) : Prop where
  sum : (x y : S) → EqR (f (join x y)) (add (f x) (f y))
  scalar : (z : K) → (x : S) → EqR (f (scale z x)) (mul z (f x))

variable {join : S → S → S} {scale : K → S → S} {add mul : K → K → K}
         {neg : K → K} {zero : K} {H : S} {J : S → Prop}
         {der corr : S → K}

/- der is d(lambda), negative correction is -sum R_i(h * dot g_i).
   Compare on a fixed decomposition h = j + c H. -/
theorem extend
    (a : Linear join scale add mul der) (b : Linear join scale add mul corr)
    (onJ : (j : S) → J j → EqR (der j) (corr j)) (onH : EqR (der H) (corr H))
    {h j : S} {c : K} (hj : J j) (e : EqR h (join j (scale c H))) :
    EqR (der h) (corr h) :=
  trans (ap der e)
  (trans (a.sum _ _)
  (trans (pair add (onJ j hj)
            (trans (a.scalar c H) (trans (ap (mul c) onH) (sym (b.scalar c H)))))
  (trans (sym (b.sum _ _)) (ap corr (sym e)))))

variable (L : Scalar add neg zero)
include L

theorem collect (x y : K) :
    EqR (add (add y x) (add x (neg y))) (add x x) :=
  trans (ap (fun u => add u (add x (neg y))) (L.comm y x))
  (trans (L.assoc x y (add x (neg y)))
  (trans (ap (add x) (ap (add y) (L.comm x (neg y))))
  (trans (ap (add x) (sym (L.assoc y (neg y) x)))
  (trans (ap (fun u => add x (add u x)) (L.comm y (neg y)))
  (trans (ap (fun u => add x (add u x)) (L.opposite y))
         (ap (add x) (L.identity x)))))))

/- U = p^2 * dot g, w = pV, B = Hessian, gK = g times the
   coefficient matrix with entries p d_i V_j - V_j d_i p.
   x = lambda(p * dot p), y = lambda(V . grad p).
   The two linear identities are the divergent term and the trace. -/
theorem contraction {sumV : V → V → V} {B : W → V} {g : T → V}
    {R : V → K} {div : W → K} {diag : T → K}
    (lin : (a b : V) → EqR (R (sumV a b)) (add (R a) (R b)))
    (parts : (w : W) → EqR (R (B w)) (div w))
    (coeff : (m : T) → EqR (R (g m)) (diag m))
    {U : V} {w : W} {m : T} {x y : K}
    (diff : EqR U (sumV (B w) (g m)))
    (prod : EqR (div w) (add y x)) (trace : EqR (diag m) (add x (neg y))) :
    EqR (R U) (add x x) :=
  trans (ap R diff)
  (trans (lin _ _)
  (trans (pair add (trans (parts w) prod) (trans (coeff m) trace)) (collect L x y)))

theorem square_constant
    (a : Linear join scale add mul der) (b : Linear join scale add mul corr)
    (onJ : (j : S) → J j → EqR (der j) (corr j)) (onH : EqR (der H) (corr H))
    {h j : S} {c : K} (hj : J j) (e : EqR h (join j (scale c H)))
    {sumV : V → V → V} {B : W → V} {g : T → V}
    {R : V → K} {div : W → K} {diag : T → K}
    (lin : (u v : V) → EqR (R (sumV u v)) (add (R u) (R v)))
    (parts : (u : W) → EqR (R (B u)) (div u))
    (coeff : (v : T) → EqR (R (g v)) (diag v))
    {U : V} {w : W} {m : T} {x y z : K}
    (diff : EqR U (sumV (B w) (g m)))
    (prod : EqR (div w) (add y x)) (trace : EqR (diag m) (add x (neg y)))
    (fixed : EqR (corr h) (neg (R U)))
    (rule : EqR z (add (der h) (add x x))) : EqR z zero :=
  let d := extend a b onJ onH hj e
  let r := contraction L lin parts coeff diff prod trace
  trans rule
    (trans (ap (fun t => add t (add x x)) (trans d (trans fixed (ap neg r))))
      (L.opposite (add x x)))

#print axioms square_constant
end ResidueTransport

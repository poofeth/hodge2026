prelude
noncomputable section
namespace PrimitiveLine
/- Isolate the perfect-pairing argument for the primitive line.
   Degree t is H. Every test against an element of I_t is generated
   by the products of I_D with the complementary degree. The quotient
   at degree t is a line, represented by a chosen element w. -/
inductive E {A : Type} (x : A) : A → Prop where
  | refl : E x x
inductive Has {A : Type} (P : A → Prop) : Prop where
  | intro : (x : A) → P x → Has P
inductive Empty : Prop
structure Both (p q : Prop) : Prop where
  fst : p
  snd : q
theorem trans {A : Type} {x y z : A} (h : E x y) (k : E y z) : E x z :=
  E.rec (motive := fun t _ => E x t) h k
theorem sym {A : Type} {x y : A} (h : E x y) : E y x :=
  E.rec (motive := fun t _ => E t x) E.refl h
theorem ap {A B : Type} (f : A → B) {x y : A} (h : E x y) : E (f x) (f y) :=
  E.rec (motive := fun t _ => E (f x) (f t)) E.refl h
variable {H K : Type}
def Orth (ev : H → H → K) (I : H → Prop) (z : K) (x : H) :=
  (u : H) → I u → E (ev x u) z
structure Pairing (ev : H → H → K) (I : H → Prop) (zero : H) (z : K)
    (mul plus : K → K → K) (scale : K → H → H)
    (add : H → H → H) (w : H) : Prop where
  left : (c : K) → (x u : H) → E (ev (scale c x) u) (mul c (ev x u))
  right : (c : K) → (u x : H) → E (ev x (scale c u)) (mul c (ev x u))
  linear : (x u v : H) → E (ev x (add u v)) (plus (ev x u) (ev x v))
  kill : (c : K) → E (mul c z) z
  vanish : (u : H) → E (ev zero u) z
  split : (t : H) → Has (fun c => Has (fun u =>
    Both (I u) (E t (add u (scale c w)))))
  perfect : (x y : H) → ((t : H) → E (ev x t) (ev y t)) → E x y
  divide : (b : K) → (E b z → Empty) → (a : K) → Has (fun c => E a (mul c b))


variable {ev : H → H → K} {I : H → Prop} {zero w : H} {z : K}
    {mul plus : K → K → K} {scale : K → H → H} {add : H → H → H}
    (P : Pairing ev I zero z mul plus scale add w)
include P

theorem reduce {x u : H} (hx : Orth ev I z x) (hu : I u) (c : K) :
    E (ev x (add u (scale c w))) (plus z (mul c (ev x w))) :=
  trans (P.linear x u (scale c w))
    (trans (ap (fun v => plus v (ev x (scale c w))) (hx u hu))
      (ap (plus z) (P.right c w x)))

theorem determine {x y : H} (hx : Orth ev I z x) (hy : Orth ev I z y)
    (v : E (ev x w) (ev y w)) : E x y :=
  P.perfect x y (fun t =>
    Has.rec (motive := fun _ => E (ev x t) (ev y t)) (fun c r =>
      Has.rec (motive := fun _ => E (ev x t) (ev y t)) (fun _u q =>
        let l := trans (ap (ev x) q.snd) (reduce P hx q.fst c)
        let b := trans (ap (ev y) q.snd) (reduce P hy q.fst c)
        trans l (trans (ap (fun a => plus z (mul c a)) v) (sym b))) r) (P.split t))

theorem nonzero {x : H} (hx : Orth ev I z x) (nz : E x zero → Empty)
    (v : E (ev x w) z) : Empty :=
  nz (determine P hx (fun u _ => P.vanish u) (trans v (sym (P.vanish w))))

theorem scaled {x : H} (h : Orth ev I z x) (c : K) : Orth ev I z (scale c x) :=
  fun u hu => trans (P.left c x u) (trans (ap (mul c) (h u hu)) (P.kill c))

theorem oneLine {x y : H} (hx : Orth ev I z x) (hy : Orth ev I z y)
    (nz : E y zero → Empty) : Has (fun c => E x (scale c y)) :=
  Has.rec (motive := fun _ => Has (fun c => E x (scale c y)))
    (fun c e => Has.intro c (determine P hx (scaled P hy c)
      (trans e (sym (P.left c y w)))))
    (P.divide (ev y w) (nonzero P hy nz) (ev x w))

theorem sameKernel {x y : H} (hx : Orth ev I z x) (hy : Orth ev I z y)
    (nz : E y zero → Empty) (v : H) (h : E (ev y v) z) : E (ev x v) z :=
  Has.rec (motive := fun _ => E (ev x v) z)
    (fun c e => trans (ap (fun t => ev t v) e)
      (trans (P.left c y v) (trans (ap (mul c) h) (P.kill c))))
    (oneLine P hx hy nz)

omit P in
theorem tangent {A B : Type} (prod : A → B → H) (test : A → Prop)
    (span : (v : H) → ((a : A) → test a → (b : B) → E (ev v (prod a b)) z) →
      (u : H) → I u → E (ev v u) z)
    (x : H) (h : (a : A) → test a → (b : B) → E (ev x (prod a b)) z) :
    Orth ev I z x :=
  span x h
/- A nonzero principal minor together with an explicit kernel
   direction. cut represents deletion of a coordinate. Injectivity
   on the zero-coordinate subspace is the checked minor hypothesis. -/
section Joint
variable {V C D L : Type} (A : V → C) (coord : V → L) (cut : C → D)
    (sub : V → V → V) (subC : C → C → C) (subL : L → L → L)
    (act : L → V → V) (nil : V) (nilC : C) (nilL : L) (v : V)
omit P in
theorem pivotKill
    (lin : (u w : V) → E (A (sub u w)) (subC (A u) (A w)))
    (cancel : E (subC nilC nilC) nilC)
    (zeroes : (a : L) → E (A (act a v)) nilC)
    (x : V) (hx : E (A x) nilC) (a : L) :
    E (A (sub x (act a v))) nilC :=
  trans (lin x (act a v))
    (trans (ap (fun b => subC b (A (act a v))) hx)
      (trans (ap (subC nilC) (zeroes a)) cancel))
omit P in
theorem jointKernel
    (lin : (u w : V) → E (A (sub u w)) (subC (A u) (A w)))
    (cancel : E (subC nilC nilC) nilC)
    (proj : (u w : V) → E (coord (sub u w)) (subL (coord u) (coord w)))
    (same : (u : L) → E (subL u u) nilL)
    (undo : (x y : V) → E (sub x y) nil → E x y)
    (zeroes : (a : L) → E (A (act a v)) nilC)
    (solve : (b : L) → Has (fun a => E (coord (act a v)) b))
    (minor : (u : V) → E (coord u) nilL → E (cut (A u)) (cut nilC) → E u nil)
    (x : V) (hx : E (A x) nilC) :
    Has (fun a => E x (act a v)) :=
  Has.rec (motive := fun _ => Has (fun a => E x (act a v)))
    (fun a h =>
      let h1 := trans (proj x (act a v))
        (trans (ap (subL (coord x)) h) (same (coord x)))
      let h2 := pivotKill A sub subC act nilC v lin cancel zeroes x hx a
      Has.intro a (undo x (act a v) (minor (sub x (act a v)) h1 (ap cut h2))))
    (solve (coord x))
end Joint
end PrimitiveLine


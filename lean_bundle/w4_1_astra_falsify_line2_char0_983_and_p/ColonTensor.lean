prelude
noncomputable section
namespace ColonTensor
/- B is the six-equation ring, W the Pfaffian quotient, D the dual of W.
   tau is the negative of the complete-intersection residue. The tensor
   relation appears only after contraction against tau. -/
inductive E {A : Type} (x : A) : A → Prop where
  | refl : E x x
inductive Has {A : Type} (P : A → Prop) : Prop where
  | intro : (a : A) → P a → Has P
theorem trans {A : Type} {x y z : A} (h : E x y) (k : E y z) : E x z :=
  E.rec (motive := fun t _ => E x t) h k
theorem sym {A : Type} {x y : A} (h : E x y) : E y x :=
  E.rec (motive := fun t _ => E t x) E.refl h
theorem ap {A B : Type} (f : A → B) {x y : A} (e : E x y) : E (f x) (f y) :=
  E.rec (motive := fun t _ => E (f x) (f t)) E.refl e
def Inj {A B : Type} (f : A → B) :=
  (x y : A) → E (f x) (f y) → E x y
def Onto {A B : Type} (f : A → B) :=
  (y : B) → Has (fun x => E (f x) y)

variable {B W K D : Type}
structure Data (mul : B → B → B) (times : W → W → W) (pi : B → W)
    (sectionMap : W → B) (tau : B → K) (ev : D → W → K)
    (cap : D → W) (inc : W → B) : Prop where
  split : (w : W) → E (pi (sectionMap w)) w
  ring : (x y : B) → E (pi (mul x y)) (times (pi x) (pi y))
  assoc : (a b c : B) → E (mul (mul a b) c) (mul a (mul b c))
  perfect : (a b : B) → ((x : B) → E (tau (mul a x)) (tau (mul b x))) → E a b
  dual : (a b : D) → ((w : W) → E (ev a w) (ev b w)) → E a b
  restrict : (b : B) → Has (fun d => (w : W) → E (ev d w) (tau (mul b (sectionMap w))))
  -- Apply equal finite dimension only to the specified linear cap map.
  dimension : Inj cap → Onto cap
  tensor : (d : D) → (x : B) → E (tau (mul (inc (cap d)) x)) (ev d (pi x))
variable {mul : B → B → B} {times : W → W → W} {pi : B → W}
    {sectionMap : W → B} {tau : B → K} {ev : D → W → K} {cap : D → W} {inc : W → B}
    (a : Data mul times pi sectionMap tau ev cap inc)

-- Equality of products on each coset is the annihilator condition.
def Annihilates (op : B → B → B) (proj : B → W) (b : B) :=
  (x y : B) → E (proj x) (proj y) → E (op b x) (op b y)
include a
theorem composite (d e : D) (h : E (inc (cap d)) (inc (cap e))) : E d e :=
  a.dual d e (fun w =>
    trans (sym (ap (ev d) (a.split w)))
    (trans (sym (a.tensor d (sectionMap w)))
    (trans (ap (fun b => tau (mul b (sectionMap w))) h)
    (trans (a.tensor e (sectionMap w)) (ap (ev e) (a.split w))))))

theorem cap_inj : Inj cap :=
  fun d e h => composite a d e (ap inc h)
theorem cap_onto : Onto cap :=
  a.dimension (cap_inj a)

theorem inc_inj : Inj inc :=
  fun x y h =>
    Has.rec (motive := fun _ => E x y)
      (fun d hd => Has.rec (motive := fun _ => E x y)
        (fun e he =>
          let same := composite a d e (trans (ap inc hd) (trans h (sym (ap inc he))))
          trans (sym hd) (trans (ap cap same) he))
        (cap_onto a y))
      (cap_onto a x)

theorem cap_ann (d : D) : Annihilates mul pi (inc (cap d)) :=
  fun x y h =>
    let b := inc (cap d)
    a.perfect (mul b x) (mul b y) (fun z =>
      let eq := trans (a.ring x z)
        (trans (ap (fun w => times w (pi z)) h) (sym (a.ring y z)))
      trans (ap tau (a.assoc b x z))
      (trans (a.tensor d (mul x z))
      (trans (ap (ev d) eq)
      (trans (sym (a.tensor d (mul y z))) (sym (ap tau (a.assoc b y z)))))))

theorem image_ann (w : W) : Annihilates mul pi (inc w) :=
  Has.rec (motive := fun _ => Annihilates mul pi (inc w))
    (fun d hd => E.rec (motive := fun v _ => Annihilates mul pi (inc v))
      (cap_ann a d) hd)
    (cap_onto a w)

theorem ann_image (b : B) (h : Annihilates mul pi b) : Has (fun w => E (inc w) b) :=
  Has.rec (motive := fun _ => Has (fun w => E (inc w) b))
    (fun d hd => Has.intro (cap d)
      (a.perfect (inc (cap d)) b (fun x =>
        trans (a.tensor d x)
        (trans (hd (pi x)) (ap tau (h (sectionMap (pi x)) x (a.split (pi x))))))))
    (a.restrict b)

variable {P : B} (transfer : (x : B) → E (inc (pi x)) (mul P x))
include transfer
theorem colon_left (x y : B) (h : E (mul P x) (mul P y)) : E (pi x) (pi y) :=
  inc_inj a (pi x) (pi y) (trans (transfer x) (trans h (sym (transfer y))))

omit a in
theorem colon_right (x y : B) (h : E (pi x) (pi y)) : E (mul P x) (mul P y) :=
  trans (sym (transfer x)) (trans (ap inc h) (transfer y))

theorem second_colon (b : B) (h : Annihilates mul pi b) : Has (fun c => E (mul P c) b) :=
  Has.rec (motive := fun _ => Has (fun c => E (mul P c) b))
    (fun w hw => Has.intro (sectionMap w)
      (trans (sym (transfer (sectionMap w))) (trans (ap inc (a.split w)) hw)))
    (ann_image a b h)
theorem multiple_ann (c : B) : Annihilates mul pi (mul P c) :=
  E.rec (motive := fun b _ => Annihilates mul pi b)
    (image_ann a (pi c)) (transfer c)

end ColonTensor


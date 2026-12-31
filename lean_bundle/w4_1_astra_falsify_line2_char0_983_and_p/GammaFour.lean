prelude
noncomputable section
namespace GammaFour
/- Signed partial permutations on the four plus four basis states.
   The sum relation has only exact zero, single and cancellation cases. -/
inductive E {A : Type} (x : A) : A → Prop where
  | refl : E x x
inductive Basis : Type where
  | b1 | b2 | b3 | b4 | b5 | b6 | b7 | b8
inductive Letter : Type where
  | a | b | c | d | e | f
inductive Arrow : Type where
  | z
  | pos : Basis → Arrow
  | neg : Basis → Arrow
open Basis Letter Arrow
def flip : Arrow → Arrow := Arrow.rec (motive := fun _ => Arrow) z neg pos
def g : Letter → Basis → Arrow :=
  Letter.rec (motive := fun _ => Basis → Arrow)
    (Basis.rec (motive := fun _ => Arrow) z z (pos b8) (neg b7) (neg b2) (pos b1) z z)
    (Basis.rec (motive := fun _ => Arrow) z (neg b8) z (pos b6) (neg b3) z (pos b1) z)
    (Basis.rec (motive := fun _ => Arrow) z (pos b7) (neg b6) z (neg b4) z z (pos b1))
    (Basis.rec (motive := fun _ => Arrow) (pos b8) z z (neg b5) z (neg b3) (pos b2) z)
    (Basis.rec (motive := fun _ => Arrow) (neg b7) z (pos b5) z z (neg b4) z (pos b2))
    (Basis.rec (motive := fun _ => Arrow) (pos b6) (neg b5) z z z z (neg b4) (pos b3))

def act (l : Letter) : Arrow → Arrow :=
  Arrow.rec (motive := fun _ => Arrow) z (g l) (fun x => flip (g l x))
def gram (i j : Letter) (x : Basis) : Arrow :=
  Letter.rec (motive := fun _ => Arrow)
    (Letter.rec (motive := fun _ => Arrow) z z z z z (pos x) j)
    (Letter.rec (motive := fun _ => Arrow) z z z z (neg x) z j)
    (Letter.rec (motive := fun _ => Arrow) z z z (pos x) z z j)
    (Letter.rec (motive := fun _ => Arrow) z z (pos x) z z z j)
    (Letter.rec (motive := fun _ => Arrow) z (neg x) z z z z j)
    (Letter.rec (motive := fun _ => Arrow) (pos x) z z z z z j)
    i

inductive Sum : Arrow → Arrow → Arrow → Prop where
  | left {v : Arrow} : Sum z v v
  | right {v : Arrow} : Sum v z v
  | cancel {v : Arrow} : Sum v (flip v) z
def Check (i j : Letter) (x : Basis) :=
  Sum (act i (g j x)) (act j (g i x)) (gram i j x)
theorem columns (i j : Letter)
    (h1 : Check i j b1) (h2 : Check i j b2) (h3 : Check i j b3) (h4 : Check i j b4)
    (h5 : Check i j b5) (h6 : Check i j b6) (h7 : Check i j b7) (h8 : Check i j b8) :
    (x : Basis) → Check i j x :=
  Basis.rec (motive := fun x => Check i j x) h1 h2 h3 h4 h5 h6 h7 h8
theorem clifford : (i j : Letter) → (x : Basis) → Check i j x :=
  Letter.rec (motive := fun i => (j : Letter) → (x : Basis) → Check i j x)
    (Letter.rec (motive := fun j => (x : Basis) → Check a j x)
      (columns a a Sum.left Sum.left Sum.left Sum.left Sum.left Sum.left Sum.left Sum.left)
      (columns a b Sum.left Sum.left Sum.left Sum.cancel Sum.cancel Sum.left Sum.left Sum.left)
      (columns a c Sum.left Sum.left Sum.cancel Sum.left Sum.cancel Sum.left Sum.left Sum.left)
      (columns a d Sum.left Sum.left Sum.left Sum.cancel Sum.left Sum.cancel Sum.left Sum.left)
      (columns a e Sum.left Sum.left Sum.cancel Sum.left Sum.left Sum.cancel Sum.left Sum.left)
      (columns a f Sum.right Sum.right Sum.left Sum.left Sum.left Sum.left Sum.right Sum.right))
    (Letter.rec (motive := fun j => (x : Basis) → Check b j x)
      (columns b a Sum.left Sum.left Sum.left Sum.cancel Sum.cancel Sum.left Sum.left Sum.left)
      (columns b b Sum.left Sum.left Sum.left Sum.left Sum.left Sum.left Sum.left Sum.left)
      (columns b c Sum.left Sum.cancel Sum.left Sum.left Sum.cancel Sum.left Sum.left Sum.left)
      (columns b d Sum.left Sum.left Sum.left Sum.cancel Sum.left Sum.left Sum.cancel Sum.left)
      (columns b e Sum.right Sum.left Sum.right Sum.left Sum.left Sum.right Sum.left Sum.right)
      (columns b f Sum.left Sum.cancel Sum.left Sum.left Sum.left Sum.left Sum.cancel Sum.left))
    (Letter.rec (motive := fun j => (x : Basis) → Check c j x)
      (columns c a Sum.left Sum.left Sum.cancel Sum.left Sum.cancel Sum.left Sum.left Sum.left)
      (columns c b Sum.left Sum.cancel Sum.left Sum.left Sum.cancel Sum.left Sum.left Sum.left)
      (columns c c Sum.left Sum.left Sum.left Sum.left Sum.left Sum.left Sum.left Sum.left)
      (columns c d Sum.right Sum.left Sum.left Sum.right Sum.left Sum.right Sum.right Sum.left)
      (columns c e Sum.left Sum.left Sum.cancel Sum.left Sum.left Sum.left Sum.left Sum.cancel)
      (columns c f Sum.left Sum.cancel Sum.left Sum.left Sum.left Sum.left Sum.left Sum.cancel))
    (Letter.rec (motive := fun j => (x : Basis) → Check d j x)
      (columns d a Sum.left Sum.left Sum.left Sum.cancel Sum.left Sum.cancel Sum.left Sum.left)
      (columns d b Sum.left Sum.left Sum.left Sum.cancel Sum.left Sum.left Sum.cancel Sum.left)
      (columns d c Sum.left Sum.right Sum.right Sum.left Sum.right Sum.left Sum.left Sum.right)
      (columns d d Sum.left Sum.left Sum.left Sum.left Sum.left Sum.left Sum.left Sum.left)
      (columns d e Sum.cancel Sum.left Sum.left Sum.left Sum.left Sum.cancel Sum.left Sum.left)
      (columns d f Sum.cancel Sum.left Sum.left Sum.left Sum.left Sum.left Sum.cancel Sum.left))
    (Letter.rec (motive := fun j => (x : Basis) → Check e j x)
      (columns e a Sum.left Sum.left Sum.cancel Sum.left Sum.left Sum.cancel Sum.left Sum.left)
      (columns e b Sum.left Sum.right Sum.left Sum.right Sum.right Sum.left Sum.right Sum.left)
      (columns e c Sum.left Sum.left Sum.cancel Sum.left Sum.left Sum.left Sum.left Sum.cancel)
      (columns e d Sum.cancel Sum.left Sum.left Sum.left Sum.left Sum.cancel Sum.left Sum.left)
      (columns e e Sum.left Sum.left Sum.left Sum.left Sum.left Sum.left Sum.left Sum.left)
      (columns e f Sum.cancel Sum.left Sum.left Sum.left Sum.left Sum.left Sum.left Sum.cancel))
    (Letter.rec (motive := fun j => (x : Basis) → Check f j x)
      (columns f a Sum.left Sum.left Sum.right Sum.right Sum.right Sum.right Sum.left Sum.left)
      (columns f b Sum.left Sum.cancel Sum.left Sum.left Sum.left Sum.left Sum.cancel Sum.left)
      (columns f c Sum.left Sum.cancel Sum.left Sum.left Sum.left Sum.left Sum.left Sum.cancel)
      (columns f d Sum.cancel Sum.left Sum.left Sum.left Sum.left Sum.left Sum.cancel Sum.left)
      (columns f e Sum.cancel Sum.left Sum.left Sum.left Sum.left Sum.left Sum.left Sum.cancel)
      (columns f f Sum.left Sum.left Sum.left Sum.left Sum.left Sum.left Sum.left Sum.left))

def word (x : Basis) := act f (act e (act d (act c (act b (g a x)))))
def negativeFifth : Basis → Arrow :=
  Basis.rec (motive := fun _ => Arrow) z z z z (neg b5) z z z
theorem ordered : (x : Basis) → E (word x) (negativeFifth x) :=
  Basis.rec (motive := fun x => E (word x) (negativeFifth x))
    E.refl E.refl E.refl E.refl E.refl E.refl E.refl E.refl

end GammaFour

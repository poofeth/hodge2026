prelude
set_option maxRecDepth 2048
noncomputable section
namespace PfaffianHilbert
/- Kernel computation of the coefficient of z^6 in
   (1+z)^6 (1+6z^2+6z^4+z^6) by truncated convolution. -/

inductive Same {A : Type} (x : A) : A → Prop where
  | id : Same x x
inductive N : Type where
  | zero : N
  | succ : N → N

open N
def add (m n : N) : N := N.rec (motive := fun _ => N) m (fun _ x => succ x) n
def mul (m n : N) : N := N.rec (motive := fun _ => N) zero (fun _ x => add x m) n
def one := succ zero
def two := succ one
def three := succ two
def four := succ three
def five := succ four
def six := succ five
def eight := add four four
def ten := add five five
def hundred := mul ten ten
def target := add hundred (add (mul eight ten) two)

/- Keep only the seven coefficients through degree six. -/
def Window := (N → N → N → N → N → N → N → N) → N
def vec (a b c d e f g : N) : Window := fun k => k a b c d e f g
def timesLinear (w : Window) : Window :=
  fun k => w (fun a b c d e f g => k a (add a b) (add b c) (add c d) (add d e) (add e f) (add f g))
def middle (w : Window) : N := w (fun _ _ _ _ _ _ g => g)
def sixSteps (w : Window) : Window :=
  timesLinear (timesLinear (timesLinear (timesLinear (timesLinear (timesLinear w)))))
def numerator := vec one zero six zero six zero one

theorem pfaffian_at_six : Same (middle (sixSteps numerator)) target := Same.id

/- 462 monomials and 15 times 21 products give 35 dependencies. -/
def fifteen := add ten five
def twentyOne := succ (mul two ten)
def thirtyFive := add (mul three ten) five
def fourSixtyTwo := add (mul four hundred) (add (mul six ten) two)
theorem dependencies :
    Same (add target (mul fifteen twentyOne)) (add fourSixtyTwo thirtyFive) := Same.id

#print axioms pfaffian_at_six
#print axioms dependencies
end PfaffianHilbert

prelude
noncomputable section
namespace TensorMoment
/- The ordinary trace can have rank zero. This proof uses only centrality
   of a tensor, with multiplication constants embedded in the algebra. -/
inductive E {A : Type} (x : A) : A → Prop where
  | refl : E x x
theorem trans {A : Type} {x y z : A} (h : E x y) (k : E y z) : E x z :=
  E.rec (motive := fun t _ => E x t) h k
theorem sym {A : Type} {x y : A} (h : E x y) : E y x :=
  E.rec (motive := fun t _ => E t x) E.refl h
theorem ap {A B : Type} (f : A → B) {x y : A} (e : E x y) : E (f x) (f y) :=
  E.rec (motive := fun t _ => E (f x) (f t)) E.refl e
theorem ap2 {A : Type} (f : A → A → A) {a b c d : A} (h : E a b) (k : E c d) :
    E (f a c) (f b d) :=
  trans (ap (fun x => f x c) h) (ap (f b) k)

inductive N : Type where
  | z : N
  | s : N → N

variable {R : Type}
def sum (add : R → R → R) (zero : R) (n : N) (f : N → R) : R :=
  N.rec (motive := fun _ => R) zero (fun i acc => add acc (f i)) n
structure Laws (add mul : R → R → R) (zero : R) : Prop where
  right : (a : R) → E (add a zero) a
  assoc : (a b c : R) → E (add (add a b) c) (add a (add b c))
  comm : (a b : R) → E (add a b) (add b a)
  dist : (a b c : R) → E (mul a (add b c)) (add (mul a b) (mul a c))
  kill : (a : R) → E (mul a zero) zero

variable {add mul : R → R → R} {zero : R}
theorem sum_eq (n : N) (f g : N → R) (same : (i : N) → E (f i) (g i)) :
    E (sum add zero n f) (sum add zero n g) :=
  N.rec (motive := fun j => E (sum add zero j f) (sum add zero j g))
    E.refl (fun j ih => ap2 add ih (same j)) n

variable (L : Laws add mul zero)
include L
theorem cross (a b c d : R) :
    E (add (add a b) (add c d)) (add (add a c) (add b d)) :=
  trans (L.assoc a b (add c d)) (trans
    (ap (add a) (trans (sym (L.assoc b c d)) (trans
      (ap (fun x => add x d) (L.comm b c)) (L.assoc c b d))))
    (sym (L.assoc a c (add b d))))

theorem sum_add (n : N) (f g : N → R) :
    E (sum add zero n (fun j => add (f j) (g j)))
      (add (sum add zero n f) (sum add zero n g)) :=
  N.rec (motive := fun t =>
    E (sum add zero t (fun j => add (f j) (g j)))
      (add (sum add zero t f) (sum add zero t g)))
    (sym (L.right zero))
    (fun j ih => trans (ap (fun a => add a (add (f j) (g j))) ih)
       (cross L _ _ _ _)) n

theorem sum_zero (n : N) : E (sum add zero n (fun _ => zero)) zero :=
  N.rec (motive := fun t => E (sum add zero t (fun _ => zero)) zero)
    E.refl (fun j ih => trans (L.right (sum add zero j (fun _ => zero))) ih) n

theorem scale (n : N) (a : R) (f : N → R) :
    E (mul a (sum add zero n f)) (sum add zero n (fun j => mul a (f j))) :=
  N.rec (motive := fun t =>
    E (mul a (sum add zero t f)) (sum add zero t (fun j => mul a (f j))))
    (L.kill a) (fun j ih => trans (L.dist a (sum add zero j f) (f j))
      (ap (fun x => add x (mul a (f j))) ih)) n

theorem exchange (m n : N) (f : N → N → R) :
    E (sum add zero m (fun j => sum add zero n (f j)))
      (sum add zero n (fun i => sum add zero m (fun j => f j i))) :=
  N.rec (motive := fun t =>
    E (sum add zero t (fun j => sum add zero n (f j)))
      (sum add zero n (fun i => sum add zero t (fun j => f j i))))
    (sym (sum_zero L n))
    (fun j ih => trans (ap (fun x => add x (sum add zero n (f j))) ih)
      (sym (sum_add L n (fun i => sum add zero j (fun k => f k i)) (f j)))) m

def trace (plus : R → R → R) (z : R) (n : N) (c : N → N → N → R) (i : N) :=
  sum plus z n (fun j => c i j j)

-- Write E as sum_i d_i tensor w_i. Only the j-th coordinate of
-- (w_j tensor 1) E = (1 tensor w_j) E is required.
theorem moment (n : N) (w d : N → R) (c : N → N → N → R)
    (central : (j : N) → E (mul (w j) (d j))
      (sum add zero n (fun i => mul (d i) (c i j j)))) :
    E (sum add zero n (fun j => mul (w j) (d j)))
      (sum add zero n (fun i => mul (d i) (trace add zero n c i))) :=
  trans (sum_eq n _ _ central)
    (trans (exchange L n n (fun j i => mul (d i) (c i j j)))
      (sum_eq n _ _ (fun i => sym (scale L n (d i) (fun j => c i j j)))))

theorem vanishing_trace (n : N) (w d : N → R) (c : N → N → N → R)
    (central : (j : N) → E (mul (w j) (d j))
      (sum add zero n (fun i => mul (d i) (c i j j))))
    (bad : (i : N) → E (trace add zero n c i) zero) :
    E (sum add zero n (fun j => mul (w j) (d j))) zero :=
  trans (moment L n w d c central)
    (trans (sum_eq n _ _ (fun i => trans (ap (mul (d i)) (bad i)) (L.kill (d i))))
           (sum_zero L n))

end TensorMoment


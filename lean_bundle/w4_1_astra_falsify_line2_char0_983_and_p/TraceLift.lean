prelude
noncomputable section
namespace TraceLift
/- Exact six-term lift before reducing by the gradient. A left context
   stores factors from right to left. An entry of I selects an odd
   derivative of D, and s is the scalar in its anticommutator. -/

inductive E {A : Type} (x : A) : A → Prop where
  | refl : E x x

theorem trans {A : Type} {x y z : A} (h : E x y) (k : E y z) : E x z :=
  E.rec (motive := fun v _ => E x v) h k
theorem sym {A : Type} {x y : A} (h : E x y) : E y x :=
  E.rec (motive := fun v _ => E v x) E.refl h
theorem ap {A B : Type} (f : A → B) {x y : A} (e : E x y) : E (f x) (f y) :=
  E.rec (motive := fun v _ => E (f x) (f v)) E.refl e

variable {A K I : Type}
def W (I A : Type) := (I → A → A) → A → A
def nil : W I A := fun _ z => z
def cons (i : I) (w : W I A) : W I A := fun f z => f i (w f z)
def left (mul : A → A → A) (one : A) (v : I → A) (w : W I A) : A :=
  w (fun i x => mul x (v i)) one
def right (mul : A → A → A) (one : A) (v : I → A) (w : W I A) : A :=
  w (fun i x => mul (v i) x) one

def marked (mul : A → A → A) (one D : A) (v : I → A) (tr : A → K) (l r : W I A) :=
  tr (mul (mul (left mul one v l) D) (right mul one v r))
def term (mul : A → A → A) (one : A) (v : I → A) (tr : A → K)
    (times : K → K → K) (s : I → K) (l : W I A) (i : I) (r : W I A) :=
  times (s i) (tr (mul (left mul one v l) (right mul one v r)))

structure Laws (mul plus : A → A → A) (scalar : K → A) (tr : A → K)
    (times add sub : K → K → K) (zero : K) : Prop where
  assoc : (a b c : A) → E (mul (mul a b) c) (mul a (mul b c))
  distribute : (l x y r : A) → E (tr (mul (mul l (plus x y)) r))
    (add (tr (mul (mul l x) r)) (tr (mul (mul l y) r)))
  scalars : (l r : A) → (s : K) → E (tr (mul (mul l (scalar s)) r))
    (times s (tr (mul l r)))
  diff : (a b c : K) → E (sub (add a b) (add b c)) (sub a c)
  plusDiff : (a b : K) → E (add (sub a b) b) a
  rotate : (a b c : K) → E (add a (add b c)) (add b (add a c))
  rightZero : (a : K) → E (add a zero) a

variable {mul plus : A → A → A} {scalar : K → A} {tr : A → K}
    {times add sub : K → K → K} {zero : K} {v : I → A} {D : A} {s : I → K}
    (L : Laws mul plus scalar tr times add sub zero)
    (anti : (i : I) → E (plus (mul D (v i)) (mul (v i) D)) (scalar (s i)))
    (one : A)

include L anti
theorem pass (l : W I A) (i : I) (r : W I A) :
    E (add (marked mul one D v tr l (cons i r)) (marked mul one D v tr (cons i l) r))
      (term mul one v tr times s l i r) :=
  let a := left mul one v l
  let b := right mul one v r
  let h := trans (sym (L.assoc (mul a D) (v i) b))
    (ap (fun t => mul t b) (L.assoc a D (v i)))
  let g := ap (fun t => mul t b) (L.assoc a (v i) D)
  trans (ap (fun z => add (tr z) (marked mul one D v tr (cons i l) r)) h)
  (trans (ap (fun z => add (tr (mul (mul a (mul D (v i))) b)) (tr z)) g)
  (trans (sym (L.distribute a _ _ b))
  (trans (ap (fun z => tr (mul (mul a z) b)) (anti i))
         (L.scalars a b _))))

def difference (mul : A → A → A) (one : A) (v : I → A) (tr : A → K)
    (times sub : K → K → K) (s : I → K) (l : W I A) (i j : I) (r : W I A) :=
  sub (term mul one v tr times s l i (cons j r))
      (term mul one v tr times s (cons i l) j r)

theorem pair (l : W I A) (i j : I) (r : W I A) :
    E (marked mul one D v tr l (cons i (cons j r)))
      (add (difference mul one v tr times sub s l i j r)
           (marked mul one D v tr (cons j (cons i l)) r)) :=
  let a := marked mul one D v tr l (cons i (cons j r))
  let b := marked mul one D v tr (cons i l) (cons j r)
  let c := marked mul one D v tr (cons j (cons i l)) r
  let h := pass L anti one l i (cons j r)
  let k := pass L anti one (cons i l) j r
  let t := trans (sym (L.diff a b c))
    (trans (ap (fun z => sub z (add b c)) h)
           (ap (sub (term mul one v tr times s l i (cons j r))) k))
  trans (sym (L.plusDiff a c)) (ap (fun u => add u c) t)

/- The boundary is supercyclicity of D against the word of seven
   odd derivatives. u denotes the free variation, a through f the
   coordinate derivatives in reverse order. -/
theorem six_term_lift (u a b c d e f : I)
    (boundary : E (add
      (marked mul one D v tr nil (cons u (cons a (cons b (cons c (cons d (cons e (cons f nil))))))))
      (marked mul one D v tr (cons f (cons e (cons d (cons c (cons b (cons a (cons u nil))))))) nil)) zero) :
    E (term mul one v tr times s nil u (cons a (cons b (cons c (cons d (cons e (cons f nil)))))))
      (add (difference mul one v tr times sub s (cons u nil) a b (cons c (cons d (cons e (cons f nil)))))
      (add (difference mul one v tr times sub s (cons b (cons a (cons u nil))) c d (cons e (cons f nil)))
           (difference mul one v tr times sub s (cons d (cons c (cons b (cons a (cons u nil))))) e f nil))) :=
  let l := cons u nil
  let m := cons b (cons a l)
  let n := cons d (cons c m)
  let r := cons e (cons f nil)
  let w := cons c (cons d r)
  let p := cons a (cons b w)
  let C := marked mul one D v tr nil (cons u p)
  let F := difference mul one v tr times sub s
  let A1 := F l a b w
  let A2 := F m c d r
  let A3 := F n e f nil
  let h1 := trans (ap (add C) (pair L anti one l a b w)) (L.rotate C A1 _)
  let h2 := trans (ap (add C) (pair L anti one m c d r)) (L.rotate C A2 _)
  let h3 := trans (ap (add C) (pair L anti one n e f nil)) (L.rotate C A3 _)
  let h4 := trans h3 (trans (ap (add A3) boundary) (L.rightZero A3))
  trans (sym (pass L anti one nil u p))
    (trans h1 (ap (add A1) (trans h2 (ap (add A2) h4))))

#print axioms six_term_lift
end TraceLift

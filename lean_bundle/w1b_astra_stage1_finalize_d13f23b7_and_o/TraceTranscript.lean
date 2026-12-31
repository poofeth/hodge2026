/- A deterministic finite decision tree cannot distinguish a perturbed
   exact sequence from the reference without a differing reading along
   its reference path. The questions may depend on all earlier answers. -/
namespace TraceTranscript
universe u v w
inductive Tree (Q : Type u) (R : Type v) (A : Type w) where
  | done : A → Tree Q R A
  | ask : Q → (R → Tree Q R A) → Tree Q R A

variable {Q : Type u} {R : Type v} {A : Type w}

def result (f : Q → R) : Tree Q R A → A
  | .done a => a
  | .ask q next => result f (next (f q))

def path (f : Q → R) : Tree Q R A → List Q
  | .done _ => []
  | .ask q next => q :: path f (next (f q))

theorem same (t : Tree Q R A) (f g : Q → R)
    (agree : ∀ q ∈ path f t, f q = g q) : result f t = result g t := by
  induction t with
  | done => rfl
  | ask q next ih =>
    have head : f q = g q := agree q (List.Mem.head _)
    rw [result,result,← head]
    apply ih
    intro p hp
    exact agree p (List.Mem.tail _ hp)

theorem witness [DecidableEq R] (t : Tree Q R A) (f g : Q → R)
    (ne : result f t ≠ result g t) : ∃ q ∈ path f t, f q ≠ g q := by
  induction t with
  | done => exact False.elim (ne rfl)
  | ask q next ih =>
    by_cases e : f q = g q
    · have h : result f (next (f q)) ≠ result g (next (f q)) := by
        rw [result,result,← e] at ne
        exact ne
      obtain ⟨p,hp,x⟩ := ih (f q) h
      exact ⟨p,List.Mem.tail _ hp,x⟩
    · exact ⟨q,List.Mem.head _,e⟩

-- At any term, every nonzero character must be seen by a word there.
-- The separate dimension bound uses this statement on the visited list.
theorem visits {I X : Type} [DecidableEq R] (t : Tree Q R A)
    (f : Q → R) (change : I → X → Q → R) (whereAt : Q → I)
    (zero : X) (detect : Q → X → Prop)
    (support : ∀ i x q, f q ≠ change i x q → whereAt q = i ∧ detect q x)
    (success : ∀ i x, x ≠ zero → result f t ≠ result (change i x) t)
    (i : I) (x : X) (hx : x ≠ zero) :
    ∃ q ∈ path f t, whereAt q = i ∧ detect q x := by
  obtain ⟨q,hq,e⟩ := witness t f (change i x) (success i x hx)
  exact ⟨q,hq,support i x q e⟩

def entries (plus : A → A → A) (a : A) : List A → List A
  | [] => [a]
  | b :: xs => plus a b :: entries plus b xs

def recover (sub : A → A → A) (zero : A) : List A → A
  | [] => zero
  | a :: xs => sub a (recover sub zero xs)

theorem alternating (plus sub : A → A → A) (zero : A)
    (cancel : ∀ a b, sub (plus a b) b = a) (terminal : ∀ a, sub a zero = a)
    (a : A) (xs : List A) :
    recover sub zero (entries plus a xs) = a := by
  induction xs generalizing a with
  | nil => exact terminal a
  | cons b xs ih => rw [entries,recover,ih,cancel]

theorem observations (plus : A → A → A) (a : A) (xs : List A) :
    (entries plus a xs).length = xs.length+1 := by
  induction xs generalizing a with
  | nil => rfl
  | cons b xs ih => rw [entries,List.length_cons,List.length_cons,ih]
end TraceTranscript

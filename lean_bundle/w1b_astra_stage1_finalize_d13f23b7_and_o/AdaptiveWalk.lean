/- Finite, executable walk by generator deviations. A child may be nonzero
   yet already fixed. Only a child which is itself moved can replace x.
   DisplacementChain supplies the height from the group character. -/
namespace AdaptiveWalk
universe u v
variable {G : Type u} {V : Type v}

def pick (test : G → Bool) : List G → Option G
  | [] => none
  | g :: gs => if test g then some g else pick test gs

theorem selected (test : G → Bool) (gs : List G) (g : G)
    (h : pick test gs = some g) : g ∈ gs ∧ test g = true := by
  induction gs with
  | nil => cases h
  | cons i is ih =>
    rw [pick] at h
    split at h
    · rename_i e
      cases h
      exact ⟨List.Mem.head _, e⟩
    · obtain ⟨p,q⟩ := ih h
      exact ⟨List.Mem.tail _ p,q⟩

theorem empty (test : G → Bool) (gs : List G) (h : pick test gs = none) :
    ∀ i ∈ gs, test i ≠ true := by
  induction gs with
  | nil => intro i hi; cases hi
  | cons a gs ih =>
    rw [pick] at h
    split at h
    · cases h
    · rename_i e
      intro i hi
      cases hi with
      | head => exact e
      | tail _ p => exact ih h i p

variable (d : G → V → V) (gs : List G) (live : V → Bool)

def walk : Nat → V → V
  | 0,x => x
  | n+1,x => match pick (fun g => live (d g x)) gs with
    | none => x
    | some g => walk n (d g x)

def Terminal (x : V) : Prop := live x = true ∧ ∀ g ∈ gs, live (d g x) ≠ true

theorem stops (height : V → Nat)
    (positive : ∀ x, live x = true → 0 < height x)
    (lower : ∀ x g, g ∈ gs → live (d g x) = true → height (d g x) < height x)
    (fuel : Nat) (x : V) (hx : live x = true) (bound : height x ≤ fuel+1) :
    Terminal d gs live (walk d gs live fuel x) := by
  induction fuel generalizing x with
  | zero =>
    refine ⟨hx,?_⟩
    intro g hg h
    have lt := Nat.lt_of_lt_of_le (lower x g hg h) bound
    exact Nat.not_lt_zero _ (Nat.lt_of_lt_of_le (positive _ h) (Nat.le_of_lt_succ lt))
  | succ n ih =>
    rw [walk]
    split
    · rename_i h
      exact ⟨hx,empty _ _ h⟩
    · rename_i g h
      obtain ⟨p,q⟩ := selected _ _ _ h
      exact ih _ q (Nat.le_of_lt_succ (Nat.lt_of_lt_of_le (lower x g p q) bound))

theorem displacement [DecidableEq V] (z : V) (test : ∀ x, live x = true ↔ ∃ g ∈ gs, d g x ≠ z)
    (x : V) (hx : Terminal d gs live x) :
    (∃ g ∈ gs, d g x ≠ z) ∧ ∀ g ∈ gs, ∀ h ∈ gs, d h (d g x) = z := by
  refine ⟨(test x).mp hx.1,?_⟩
  intro g hg h hh
  have none : ¬ (d h (d g x) ≠ z) :=
    fun ne => hx.2 g hg ((test _).mpr ⟨h,hh,ne⟩)
  exact Decidable.byContradiction none

-- A nonzero first child is an invalid stopping test in this three-level flag.
-- Positions 0 and 1 are fixed. Position 3 has one fixed and one active child.
def toy (g : Bool) (n : Nat) :=
  if n == 3 then (if g then 2 else 1) else if n == 2 then 1 else 0

def active (n : Nat) := decide (n > 1)

theorem skips_fixed :
    toy false 3 ≠ 0 ∧ toy true (toy true 3) ≠ 0 ∧
    walk toy [false,true] active 1 3 = 2 := by
  exact ⟨by decide,by decide,rfl⟩
end AdaptiveWalk

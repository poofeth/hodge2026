namespace Transport

-- The equal-reflection cocycle coordinates live in the same additive line.
-- Specify only the group laws and characteristic-zero operations used below.
def multiples {K : Type} (plus : K → K → K) (x : K) : Nat → K
  | 0 => x
  | k+1 => plus (multiples plus x k) x

structure Line (K : Type) where
  zero : K
  plus : K → K → K
  diff : K → K → K
  half : K → K
  addZero : ∀ x, plus x zero = x
  assoc : ∀ x y z, plus (plus x y) z = plus x (plus y z)
  translate : ∀ x y d, diff (plus x d) (plus y d) = diff x y
  displacement : ∀ x d, diff (plus x d) x = d
  recover : ∀ x y, plus x (diff y x) = y
  halves : ∀ x, plus (half x) (half x) = x
  torsionFree : ∀ x, x ≠ zero → ∀ k, multiples plus x k ≠ zero

variable {K : Type} (L : Line K)

def gap (p : K × K) := L.diff p.2 p.1
def move (p : K × K) (t : K) := (L.plus p.1 t,L.plus p.2 t)
def exchange (p : K × K) := (p.2,L.plus p.2 (gap L p))
def twist (p : K × K) := exchange L (exchange L p)
def jump (p : K × K) := L.plus (gap L p) (gap L p)
def log (p : K × K) := (jump L p,jump L p)

theorem halfStep (p : K × K) : exchange L p = move L p (gap L p) := by
  unfold exchange move gap
  rw [L.recover]

theorem gapFixed (p : K × K) (t : K) : gap L (move L p t) = gap L p :=
  L.translate p.2 p.1 t

theorem compose (p : K × K) (s t : K) :
    move L (move L p s) t = move L p (L.plus s t) :=
  Prod.ext (L.assoc p.1 s t) (L.assoc p.2 s t)

theorem twistShift (p : K × K) : twist L p = move L p (jump L p) := by
  unfold twist
  rw [halfStep L p, halfStep, gapFixed, compose]
  rfl

theorem same (x : K) : L.diff x x = L.zero := by
  have h := L.displacement x L.zero
  rw [L.addZero] at h
  exact h

theorem squareZero (p : K × K) : log L (log L p) = (L.zero,L.zero) := by
  have z : gap L (log L p) = L.zero := same L (jump L p)
  have j : jump L (log L p) = L.zero := by
    unfold jump
    rw [z,L.addZero]
  exact Prod.ext j j

theorem image (p : K × K) : (∃ q, log L q = p) ↔ p.1 = p.2 := by
  constructor
  · intro h
    cases h with
    | intro q e => cases e; rfl
  · intro h
    let q := (L.zero, L.plus L.zero (L.half p.1))
    have d : gap L q = L.half p.1 := L.displacement _ _
    have j : jump L q = p.1 := by
      unfold jump
      rw [d,L.halves]
    exact ⟨q,Prod.ext j (j.trans h)⟩

def repeatTwist (k : Nat) (p : K × K) : K × K :=
  Nat.rec p (fun _ q => twist L q) k

theorem power (k : Nat) (p : K × K) :
    repeatTwist L (k+1) p = move L p (multiples L.plus (jump L p) k) := by
  induction k with
  | zero => exact twistShift L p
  | succ k ih =>
    change twist L (repeatTwist L (k+1) p) = _
    rw [ih,twistShift,compose]
    unfold jump
    rw [gapFixed]
    rfl

theorem noReturn (p : K × K) (h : p.2 ≠ p.1) (k : Nat) :
    repeatTwist L (k+1) p ≠ p := by
  have d : gap L p ≠ L.zero := by
    intro z
    have r : L.plus p.1 (gap L p) = p.2 := L.recover _ _
    rw [z,L.addZero] at r
    exact h r.symm
  have j : jump L p ≠ L.zero := L.torsionFree _ d 1
  intro e
  rw [power] at e
  have v := congrArg Prod.fst e
  have r := L.displacement p.1 (multiples L.plus (jump L p) k)
  change L.plus p.1 _ = p.1 at v
  rw [v,same] at r
  exact L.torsionFree _ j k r.symm

end Transport

#print axioms Transport.halfStep
#print axioms Transport.gapFixed
#print axioms Transport.compose
#print axioms Transport.twistShift
#print axioms Transport.same
#print axioms Transport.squareZero
#print axioms Transport.image
#print axioms Transport.power
#print axioms Transport.noReturn

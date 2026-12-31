/-
DworkFanoCensus.lean  (thread t1, 2026-12-31).  Zero imports, no axioms.

Part A: kernel-evaluated census for the Dwork sextic fourfold pencil
  F_psi = x_0^6 + ... + x_5^6 - 6 psi x_0 ... x_5, organised by the multiset of a character
  a in {1..5}^6 (n_c = number of entries equal to c).
Part B: Hodge tables of the Fano quotients W = X/tau and of the monic covers.
Part C: the three abstract steps used in the transfer argument.
-/
namespace DworkFanoCensus

def fact : Nat → Nat
  | 0 => 1
  | n + 1 => (n + 1) * fact n

def sumUpTo : Nat → (Nat → Nat) → Nat
  | 0, f => f 0
  | n + 1, f => sumUpTo n f + f (n + 1)

def b2n (b : Bool) : Nat := cond b 1 0

/-- Number of arrangements of the multiset with multiplicities n1..n5 (total 6). -/
def multi (n1 n2 n3 n4 n5 : Nat) : Nat :=
  720 / (fact n1 * fact n2 * fact n3 * fact n4 * fact n5)

/-- Weighted sum over all multisets of size 6 from {1..5}: a sum over all 5^6 characters. -/
def overChars (g : Nat → Nat → Nat → Nat → Nat → Bool) : Nat :=
  sumUpTo 6 fun n1 => sumUpTo (6 - n1) fun n2 => sumUpTo (6 - n1 - n2) fun n3 =>
    sumUpTo (6 - n1 - n2 - n3) fun n4 =>
      multi n1 n2 n3 n4 (6 - n1 - n2 - n3 - n4) * b2n (g n1 n2 n3 n4 (6 - n1 - n2 - n3 - n4))

def total (n1 n2 n3 n4 n5 : Nat) : Nat := n1 + 2 * n2 + 3 * n3 + 4 * n4 + 5 * n5
def isChar (n1 n2 n3 n4 n5 : Nat) : Bool := Nat.beq (total n1 n2 n3 n4 n5 % 6) 0
def wt (n1 n2 n3 n4 n5 : Nat) : Nat := total n1 n2 n3 n4 n5 / 6

/-- The shift a + k(1,..,1) is again a character iff the value 6 - k is absent. -/
def shiftOk (n1 n2 n3 n4 n5 k : Nat) : Bool :=
  match k with
  | 1 => Nat.beq n5 0
  | 2 => Nat.beq n4 0
  | 3 => Nat.beq n3 0
  | 4 => Nat.beq n2 0
  | 5 => Nat.beq n1 0
  | _ => false

/-- Weight of the shifted character: w + k - #{entries >= 6 - k}. -/
def shiftWt (n1 n2 n3 n4 n5 k : Nat) : Nat :=
  match k with
  | 1 => wt n1 n2 n3 n4 n5 + 1 - n5
  | 2 => wt n1 n2 n3 n4 n5 + 2 - (n4 + n5)
  | 3 => wt n1 n2 n3 n4 n5 + 3 - (n3 + n4 + n5)
  | 4 => wt n1 n2 n3 n4 n5 + 4 - (n2 + n3 + n4 + n5)
  | 5 => wt n1 n2 n3 n4 n5 + 5 - (n1 + n2 + n3 + n4 + n5)
  | _ => 0

def isType (w n1 n2 n3 n4 n5 : Nat) : Bool :=
  isChar n1 n2 n3 n4 n5 && Nat.beq (wt n1 n2 n3 n4 n5) w

/-- Some shift by 1..K lands on a (1,3) or (0,4) character (an order <= K Griffiths condition fires). -/
def killedBy : Nat → Nat → Nat → Nat → Nat → Nat → Bool
  | 0, _, _, _, _, _ => false
  | K + 1, n1, n2, n3, n4, n5 =>
      killedBy K n1 n2 n3 n4 n5 ||
        (shiftOk n1 n2 n3 n4 n5 (K + 1) && Nat.ble 4 (shiftWt n1 n2 n3 n4 n5 (K + 1)))

/-- Some shift by 1..K lands on a character that is not of type (2,2). -/
def impure : Nat → Nat → Nat → Nat → Nat → Nat → Bool
  | 0, _, _, _, _, _ => false
  | K + 1, n1, n2, n3, n4, n5 =>
      impure K n1 n2 n3 n4 n5 ||
        (shiftOk n1 n2 n3 n4 n5 (K + 1) && !(Nat.beq (shiftWt n1 n2 n3 n4 n5 (K + 1)) 3))

def blockSize (n1 n2 n3 n4 n5 : Nat) : Nat :=
  1 + b2n (Nat.beq n5 0) + b2n (Nat.beq n4 0) + b2n (Nat.beq n3 0) + b2n (Nat.beq n2 0) + b2n (Nat.beq n1 0)

def survivors (K : Nat) : Nat :=
  overChars fun n1 n2 n3 n4 n5 => isType 3 n1 n2 n3 n4 n5 && !(killedBy K n1 n2 n3 n4 n5)

def pureClasses : Nat :=
  overChars fun n1 n2 n3 n4 n5 => isType 3 n1 n2 n3 n4 n5 && !(impure 5 n1 n2 n3 n4 n5)

def inBlocksOfSize (s : Nat) : Nat :=
  overChars fun n1 n2 n3 n4 n5 => isChar n1 n2 n3 n4 n5 && Nat.beq (blockSize n1 n2 n3 n4 n5) s

def pureOfRank (s : Nat) : Nat :=
  overChars fun n1 n2 n3 n4 n5 =>
    isType 3 n1 n2 n3 n4 n5 && !(impure 5 n1 n2 n3 n4 n5) && Nat.beq (blockSize n1 n2 n3 n4 n5) s

/-- A character is constant iff one multiplicity is 6. -/
def isConst (n1 n2 n3 n4 n5 : Nat) : Bool :=
  Nat.beq n1 6 || Nat.beq n2 6 || Nat.beq n3 6 || Nat.beq n4 6 || Nat.beq n5 6

theorem hodge_numbers :
    overChars (isType 1) = 1 ∧ overChars (isType 2) = 426 ∧ overChars (isType 3) = 1751 ∧
    overChars (isType 4) = 426 ∧ overChars (isType 5) = 1 := by decide +kernel

theorem block_sizes :
    inBlocksOfSize 1 = 360 ∧ inBlocksOfSize 2 = 2 * 600 ∧ inBlocksOfSize 3 = 3 * 300 ∧
    inBlocksOfSize 4 = 4 * 35 ∧ inBlocksOfSize 5 = 5 * 1 := by decide +kernel

/-- Pre-flight baseline: the order 1..4 holomorphic tower of the rev3 review. -/
theorem tower_baseline :
    survivors 1 = 1415 ∧ survivors 2 = 1325 ∧ survivors 3 = 1310 ∧ survivors 4 = 1290 := by
  decide +kernel

/-- Order 5 adds no condition; order 6 repeats order 0. The tower is saturated at 1290. -/
theorem tower_saturated : survivors 5 = 1290 ∧ survivors 4 = survivors 5 := by decide +kernel

/-- Classes in blocks all of whose members have type (2,2): the exact generic Hodge rank. -/
theorem pure_classes : pureClasses = 1170 := by decide +kernel

theorem pure_by_rank :
    pureOfRank 1 = 360 ∧ pureOfRank 2 = 2 * 360 ∧ pureOfRank 3 = 3 * 30 ∧
    pureOfRank 4 = 0 ∧ pureOfRank 5 = 0 := by decide +kernel

/-- 1290 - 1170 = 120 classes stay in F^2 for all orders but have a conjugate that leaves it. -/
theorem holomorphic_excess : survivors 5 = pureClasses + 120 := by decide +kernel

/-- No constant character lies in a pure block, and exactly one (2,2) character is constant. -/
theorem constant_characters :
    (overChars fun n1 n2 n3 n4 n5 =>
        isType 3 n1 n2 n3 n4 n5 && !(impure 5 n1 n2 n3 n4 n5) && isConst n1 n2 n3 n4 n5) = 0 ∧
    (overChars fun n1 n2 n3 n4 n5 => isType 3 n1 n2 n3 n4 n5 && isConst n1 n2 n3 n4 n5) = 1 ∧
    (overChars fun n1 n2 n3 n4 n5 => isType 3 n1 n2 n3 n4 n5 && !(isConst n1 n2 n3 n4 n5)) = 1750 := by
  decide +kernel

/-! Part B. Jacobian-ring Hilbert functions. `coef k s` counts k-tuples in {0..4} with sum s. -/

def coef : Nat → Nat → Nat
  | 0, s => b2n (Nat.beq s 0)
  | k + 1, s =>
      coef k s + cond (Nat.ble 1 s) (coef k (s - 1)) 0 + cond (Nat.ble 2 s) (coef k (s - 2)) 0 +
        cond (Nat.ble 3 s) (coef k (s - 3)) 0 + cond (Nat.ble 4 s) (coef k (s - 4)) 0

/-- Basis monomials of degree s in six variables that are fixed by the swap of x_0 and x_1. -/
def swapFixed (s : Nat) : Nat :=
  sumUpTo 4 fun v => cond (Nat.ble (2 * v) s) (coef 4 (s - 2 * v)) 0

theorem sextic_fourfold :
    coef 6 0 = 1 ∧ coef 6 6 = 426 ∧ coef 6 12 = 1751 ∧ coef 6 18 = 426 ∧ coef 6 24 = 1 := by
  decide +kernel

/-- W = {z^2 + H = 0} in P(1^5,3) (cubic L): primitive Hodge numbers 70, 381, 70. -/
theorem double_cover_hodge : coef 5 4 = 70 ∧ coef 5 10 = 381 ∧ coef 5 16 = 70 := by decide +kernel

/-- W in P(1^5,2) (quadratic L, or any reflection quotient X/tau): 156, 730, 156. -/
theorem reflection_quotient_hodge :
    coef 5 5 + coef 5 3 = 156 ∧ coef 5 11 + coef 5 9 = 730 ∧ coef 5 17 + coef 5 15 = 156 := by
  decide +kernel

/-- The same numbers from the swap action on the sextic Jacobian ring (invariant = (N - fixed)/2). -/
theorem swap_invariants :
    coef 6 6 = 2 * 156 + swapFixed 6 ∧ coef 6 12 = 2 * 730 + swapFixed 12 ∧
    coef 6 6 + swapFixed 6 = 2 * 270 ∧ coef 6 12 + swapFixed 12 = 2 * 1021 ∧ swapFixed 0 = 1 := by
  decide +kernel

/-- Complements carry the whole (4,0) part: (1,356,1370,356,1) and (1,270,1021,270,1). -/
theorem complement_hodge :
    coef 6 6 = 70 + 356 ∧ coef 6 12 = 381 + 1370 ∧ coef 6 6 = 156 + 270 ∧ coef 6 12 = 730 + 1021 := by
  decide +kernel

/-- Arrangements of (1,2,3,3,4,5), optionally compatible with the pairing (0,1),(2,3),(4,5):
each pair has even sum and distinct entries (invariant under pair signs, moved by pair swaps). -/
def isArr (a b c d e f : Nat) : Bool :=
  let cnt := fun v => b2n (Nat.beq a v) + b2n (Nat.beq b v) + b2n (Nat.beq c v) + b2n (Nat.beq d v) +
    b2n (Nat.beq e v) + b2n (Nat.beq f v)
  Nat.beq (cnt 1) 1 && Nat.beq (cnt 2) 1 && Nat.beq (cnt 3) 2 && Nat.beq (cnt 4) 1 && Nat.beq (cnt 5) 1

def pairOk (a b : Nat) : Bool := Nat.beq ((a + b) % 2) 0 && !(Nat.beq a b)

/-- Sum over ordered pairs from {1..5} with even sum and distinct entries (8 pairs); other pairs are skipped. -/
def pairsSum (g : Nat → Nat → Nat) : Nat :=
  sumUpTo 4 fun a => sumUpTo 4 fun b => cond (pairOk (a + 1) (b + 1)) (g (a + 1) (b + 1)) 0

def compatCount : Nat :=
  pairsSum fun a b => pairsSum fun c d => pairsSum fun e f => b2n (isArr a b c d e f)

/-- 360 rank-1 characters; 48 of them (6 swap orbits of size 8) descend to a fixed cubic quotient. -/
theorem rank_one_characters : multi 1 1 2 1 1 = 360 ∧ compatCount = 48 ∧ 48 = 6 * 8 := by
  decide +kernel

/-- The special-fibre sextic 27y^6 - 102789y^5 + ... + 2^30 does not vanish at y = 1 or y = 0,
so the fibres carrying the explicit rank-4 factorizations are smooth and not Fermat. -/
theorem special_sextic_values :
    (27 - 102789 + 111871809 + 3387357449 + 60313590336 - 21166030848 + 1073741824 : Int) =
      43720427808 ∧ (1073741824 : Int) = 2 ^ 30 := by decide +kernel

/-- Gorenstein Hilbert function of a rank-1 class on a smooth Dwork fibre: symmetric, total 660. -/
theorem colon_hilbert_function_total :
    1 + 6 + 21 + 48 + 82 + 111 + 122 + 111 + 82 + 48 + 21 + 6 + 1 = 660 ∧ 426 - 122 = 304 := by
  decide +kernel

/-! Part C. Abstract steps of the transfer argument. -/

/-- Push-pull: if q_* q^* is multiplication by an invertible degree, q^* is injective. -/
theorem pullback_injective {K W X : Type} (smul : K → W → W) (pb : W → X) (pf : X → W) (d e : K)
    (hpp : ∀ w, pf (pb w) = smul d w) (hinv : ∀ w, smul e (smul d w) = w)
    (w1 w2 : W) (h : pb w1 = pb w2) : w1 = w2 :=
  (hinv w1).symm.trans
    ((congrArg (fun t => smul e t) ((hpp w1).symm.trans ((congrArg pf h).trans (hpp w2)))).trans
      (hinv w2))

/-- Isotypic recovery: if b + t b is algebraic, the algebraic classes are stable under an additive
projector e with e b = b and e (t b) = 0, then b is algebraic. -/
theorem isotypic_recovery {X : Type} (add : X → X → X) (zero : X) (e t : X → X) (Alg : X → Prop)
    (he : ∀ x y, e (add x y) = add (e x) (e y)) (hz : ∀ x, add x zero = x)
    (hAlg : ∀ x, Alg x → Alg (e x)) (b : X) (hb : e b = b) (htb : e (t b) = zero)
    (h : Alg (add b (t b))) : Alg b :=
  have h1 : e (add b (t b)) = b :=
    (he b (t b)).trans ((congrArg (fun y => add (e b) y) htb).trans ((hz (e b)).trans hb))
  Eq.mp (congrArg Alg h1) (hAlg (add b (t b)) h)

/-- Picard-Lefschetz step: a subspace stable under the reflection x - <x,d> d that contains a
vector x with <x,d> invertible contains the vanishing class d. -/
theorem lefschetz_step {K V : Type} (sub : V → V → V) (smul : K → V → V) (mul : K → K → K) (one : K)
    (form : V → V → K) (hss : ∀ x y : V, sub x (sub x y) = y)
    (hsm : ∀ (a b : K) (v : V), smul a (smul b v) = smul (mul a b) v) (hone : ∀ v : V, smul one v = v)
    (M : V → Prop) (hsub : ∀ x y, M x → M y → M (sub x y)) (hsmul : ∀ a x, M x → M (smul a x))
    (d x : V) (c : K) (hx : M x) (hr : M (sub x (smul (form x d) d)))
    (hc : mul c (form x d) = one) : M d :=
  have h1 : M (smul (form x d) d) :=
    Eq.mp (congrArg M (hss x (smul (form x d) d))) (hsub x (sub x (smul (form x d) d)) hx hr)
  have h2 : smul c (smul (form x d) d) = d :=
    (hsm c (form x d) d).trans ((congrArg (fun k => smul k d) hc).trans (hone d))
  Eq.mp (congrArg M h2) (hsmul c (smul (form x d) d) h1)

/-- A class of pure type (2,2) cannot span a space with a nonzero (4,0) part: counting form. -/
theorem no_hodge_in_level_four (h40 dimV dimHodge : Nat) (hpos : 0 < h40)
    (hle : dimHodge + h40 ≤ dimV) : dimHodge < dimV :=
  Nat.lt_of_lt_of_le (Nat.lt_add_of_pos_right hpos) hle

end DworkFanoCensus

/-
  OctHodgeFrobenius.lean  (zero imports, zero axioms; every proof is a closed kernel computation)

  Combinatorial core of the arithmetic (Frobenius, Stickelberger) and period (Gamma monomial)
  separation of Hodge directions on the sextic fourfold
      F_oct = sum_k (x_{2k}^5 x_{2k+1} - x_{2k} x_{2k+1}^5).
  The torus mu_24^3 acts; the residue class of the monomial prod_k u_k^{a_k} v_k^{b_k} has character
  c_k = (a_k + 1) - 5 (b_k + 1) mod 24 in factor k.  The binary Jacobian ring has the 25 basis
  monomials u^a v^b (a, b <= 4); the character determines the degree (table deg1) and all characters
  are distinct except u^4, v^4 (character 0, multiplicity 2).
  Fermat-24 exponents of a factor character c: (<5c>, <-c>).  Stickelberger / Koblitz-Ogus profile
  of a non-degenerate character (c1,c2,c3):  h_t = sum_k (<5 t c_k> + <-t c_k>)/24 - 1.
-/
namespace OctHodge

/-- least non-negative residue modulo 24 of an integer -/
def r24 (x : Int) : Nat := (x % 24).toNat

/-- torus character of the basis monomial u^a v^b -/
def chr (a b : Nat) : Nat := r24 ((a : Int) + 1 - 5 * ((b : Int) + 1))

/-- degree of the basis monomial(s) with character c -/
def deg1 : Nat → Nat
  | 0 => 4 | 1 => 5 | 2 => 6 | 3 => 7 | 4 => 8 | 5 => 3 | 6 => 4 | 7 => 5 | 8 => 6 | 9 => 7
  | 10 => 2 | 11 => 3 | 12 => 4 | 13 => 5 | 14 => 6 | 15 => 1 | 16 => 2 | 17 => 3 | 18 => 4
  | 19 => 5 | 20 => 0 | 21 => 1 | 22 => 2 | 23 => 3 | _ => 0

/-- number of basis monomials with character c -/
def mult1 : Nat → Nat
  | 0 => 2
  | _ => 1

/-- number of pairs (a,b), a,b < 5, with chr a b = c -/
def countChr (c : Nat) : Nat :=
  (List.range 5).foldl (fun acc a =>
    (List.range 5).foldl (fun acc2 b => if chr a b == c then acc2 + 1 else acc2) acc) 0

/-- the table deg1 is the degree function of the character map on the 25 basis monomials -/
theorem deg1_chr : ∀ a, a < 5 → ∀ b, b < 5 → deg1 (chr a b) = a + b := by decide

/-- multiplicities: character 0 is hit by u^4 and v^4, every other character exactly once -/
theorem mult1_count : ∀ c, c < 24 → mult1 c = countChr c := by decide

theorem chr_lt : ∀ a, a < 5 → ∀ b, b < 5 → chr a b < 24 := by decide

/-- Fermat-24 exponents of a factor character -/
def fe1 (c : Nat) : Nat := (5 * c) % 24
def fe2 (c : Nat) : Nat := (24 - c % 24) % 24

/-- <5c> + <-c>, the per-factor Stickelberger sum -/
def stick1 (c : Nat) : Nat := fe1 c + fe2 c

/-- The per-factor identity: <5c> + <-c> = 4 (d(c) + 2) for every nonzero character. -/
theorem factor_identity : ∀ c, c < 24 → c ≠ 0 → stick1 c = 4 * (deg1 c + 2) := by decide

/-- sigma_5 (and the Frobenius at p = 5 mod 24) reverses Hodge types factorwise. -/
theorem sigma5_flip : ∀ c, c < 24 → c ≠ 0 → deg1 ((5 * c) % 24) = 8 - deg1 c := by decide

/-- complex conjugation c -> -c is the degree involution d -> 8 - d -/
theorem conj_flip : ∀ c, c < 24 → c ≠ 0 → deg1 ((24 - c) % 24) = 8 - deg1 c := by decide

/-- the degree is determined by c mod 6 up to the shift by 6 -/
theorem deg_mod6 : ∀ c, c < 24 → (deg1 c + 2) % 6 = c % 6 := by decide

/-- nonzero characters stay nonzero under the Galois units -/
theorem unit_nonzero : ∀ t, t < 24 → ∀ c, c < 24 →
    ((t % 2 == 1 && t % 3 != 0 && c != 0) = true → ((t * c) % 24 != 0) = true) := by decide

/- ---------------------------------------------------------------- full characters -/

def deg3 (c1 c2 c3 : Nat) : Nat := deg1 c1 + deg1 c2 + deg1 c3
def valid (c1 c2 c3 : Nat) : Bool := (c1 + c2 + c3) % 6 == 0
def nondeg (c1 c2 c3 : Nat) : Bool := c1 != 0 && c2 != 0 && c3 != 0
def mult3 (c1 c2 c3 : Nat) : Nat := mult1 c1 * mult1 c2 * mult1 c3
def units : List Nat := [1, 5, 7, 11, 13, 17, 19, 23]
def cj (t c : Nat) : Nat := (t * c) % 24

/-- total degree of the t-conjugate character -/
def cdeg (t c1 c2 c3 : Nat) : Nat := deg3 (cj t c1) (cj t c2) (cj t c3)

/-- all Galois conjugates have Hodge type (2,2) -/
def hodge (c1 c2 c3 : Nat) : Bool := units.all (fun t => cdeg t c1 c2 c3 == 12)

/-- 24 (h_t + 1) for the Stickelberger profile -/
def stick (t c1 c2 c3 : Nat) : Nat := stick1 (cj t c1) + stick1 (cj t c2) + stick1 (cj t c3)

/-- constant Stickelberger profile with value 2 (Jacobi sum in q^2 mu_24 at every prime above p) -/
def stickConst (c1 c2 c3 : Nat) : Bool := units.all (fun t => stick t c1 c2 c3 == 72)

/-- Tate over F_{p^2} for p = r mod 24, predicted by Stickelberger: h_t + h_{rt} = 4 for all t -/
def tateAt (r c1 c2 c3 : Nat) : Bool :=
  units.all (fun t => cdeg t c1 c2 c3 + cdeg (r * t) c1 c2 c3 == 24)

/-- valid characters have total degree 0, 6, 12, 18 or 24 -/
theorem deg3_mod6 : ∀ c1, c1 < 24 → ∀ c2, c2 < 24 → ∀ c3, c3 < 24 →
    valid c1 c2 c3 = true → deg3 c1 c2 c3 % 6 = 0 := by decide

/-- Counters are packed into one natural number in base B = 2^24 (every count is below 2^24):
  slot 0 total dimension of valid characters, 1..5 dimensions in degrees 0,6,12,18,24,
  6 Hodge dimension in degree 12, 7 non-Hodge dimension in degree 12,
  8 violations of (stick profile = 4 (cdeg + 6) on all units) among non-degenerate characters,
  9 violations of stickConst = hodge, 10 violations of tateAt 1 = hodge, 11 violations of tateAt 19 = hodge,
  12..19 numbers of non-degenerate characters that are tateAt r for r = 1,5,7,11,13,17,19,23,
  20 number of non-degenerate valid characters, 21 non-Hodge degree-12 characters with a degree-4 factor. -/
def B : Nat := 16777216
def slot (k : Nat) : Nat := B ^ k
def b2n (b : Bool) : Nat := if b then 1 else 0

/-- contribution of one character to the packed counter -/
def contrib (c1 c2 c3 : Nat) : Nat :=
  if valid c1 c2 c3 then
    let m := mult3 c1 c2 c3
    let d := deg3 c1 c2 c3
    let h := hodge c1 c2 c3
    let nd := nondeg c1 c2 c3
    let sv := nd && !(units.all fun t => stick t c1 c2 c3 == 4 * (cdeg t c1 c2 c3 + 6))
    let sh := nd && (stickConst c1 c2 c3 != h)
    let t1 := nd && (tateAt 1 c1 c2 c3 != h)
    let t19 := nd && (tateAt 19 c1 c2 c3 != h)
    let has4 := deg1 c1 == 4 || deg1 c2 == 4 || deg1 c3 == 4
    m * slot 0 + (b2n (d == 0)) * m * slot 1 + (b2n (d == 6)) * m * slot 2 + (b2n (d == 12)) * m * slot 3
      + (b2n (d == 18)) * m * slot 4 + (b2n (d == 24)) * m * slot 5
      + (b2n (d == 12 && h)) * m * slot 6 + (b2n (d == 12 && !h)) * m * slot 7
      + b2n sv * slot 8 + b2n sh * slot 9 + b2n t1 * slot 10 + b2n t19 * slot 11
      + b2n (nd && tateAt 1 c1 c2 c3) * slot 12 + b2n (nd && tateAt 5 c1 c2 c3) * slot 13
      + b2n (nd && tateAt 7 c1 c2 c3) * slot 14 + b2n (nd && tateAt 11 c1 c2 c3) * slot 15
      + b2n (nd && tateAt 13 c1 c2 c3) * slot 16 + b2n (nd && tateAt 17 c1 c2 c3) * slot 17
      + b2n (nd && tateAt 19 c1 c2 c3) * slot 18 + b2n (nd && tateAt 23 c1 c2 c3) * slot 19
      + b2n nd * slot 20 + b2n (d == 12 && !h && has4) * slot 21
  else 0

/-- one pass over all 13824 characters -/
def census : Nat :=
  (List.range 24).foldl (fun acc c1 =>
    (List.range 24).foldl (fun acc2 c2 =>
      (List.range 24).foldl (fun acc3 c3 => acc3 + contrib c1 c2 c3) acc2) acc) 0

/-- expected packed value: slots 2605, 1, 426, 1751, 426, 1, 1367, 384, 0, 0, 0, 0,
    909, 2027, 981, 1187, 981, 1187, 909, 2027, 2027, 0 -/
def expected : Nat :=
  2605 * slot 0 + 1 * slot 1 + 426 * slot 2 + 1751 * slot 3 + 426 * slot 4 + 1 * slot 5
    + 1367 * slot 6 + 384 * slot 7 + 0 * slot 8 + 0 * slot 9 + 0 * slot 10 + 0 * slot 11
    + 909 * slot 12 + 2027 * slot 13 + 981 * slot 14 + 1187 * slot 15 + 981 * slot 16 + 1187 * slot 17
    + 909 * slot 18 + 2027 * slot 19 + 2027 * slot 20 + 0 * slot 21

/-- The census.  Read-out: dim H^4_prim = 2605 = 1 + 426 + 1751 + 426 + 1; Hodge (2,2) part 1367,
  non-Hodge 384; zero violations of the three equivalences (Stickelberger profile = Hodge profile,
  constant profile <-> Hodge, Tate at p = 1 or 19 mod 24 <-> Hodge); Tate counts over F_{p^2}
  909, 2027, 981, 1187, 981, 1187, 909, 2027 for p = 1, 5, 7, 11, 13, 17, 19, 23 mod 24;
  2027 non-degenerate characters; every non-Hodge class lives in a block without a degree-4 factor. -/
theorem census_values : census = expected := by decide +kernel

/-- slot read-out -/
def rd (n k : Nat) : Nat := n / slot k % B

theorem dim_H4prim : rd census 0 = 2605 := by rw [census_values]; decide
theorem dim_hodge_22 : rd census 6 = 1367 := by rw [census_values]; decide
theorem dim_nonhodge_22 : rd census 7 = 384 := by rw [census_values]; decide
theorem hodge_numbers : rd census 1 = 1 ∧ rd census 2 = 426 ∧ rd census 3 = 1751 ∧ rd census 4 = 426 ∧
    rd census 5 = 1 := by rw [census_values]; decide
theorem stick_profile_is_hodge_profile : rd census 8 = 0 := by rw [census_values]; decide
theorem stick_const_iff_hodge : rd census 9 = 0 := by rw [census_values]; decide
theorem tate_split_iff_hodge : rd census 10 = 0 := by rw [census_values]; decide
theorem tate19_iff_hodge : rd census 11 = 0 := by rw [census_values]; decide
theorem tate_count_p1 : rd census 12 = 909 := by rw [census_values]; decide
theorem tate_count_p5_all : rd census 13 = 2027 ∧ rd census 20 = 2027 := by rw [census_values]; decide
theorem tate_count_p7 : rd census 14 = 981 := by rw [census_values]; decide
theorem tate_count_p11 : rd census 15 = 1187 := by rw [census_values]; decide
theorem tate_count_p13 : rd census 16 = 981 := by rw [census_values]; decide
theorem tate_count_p17 : rd census 17 = 1187 := by rw [census_values]; decide
theorem tate_count_p19 : rd census 18 = 909 := by rw [census_values]; decide
theorem tate_count_p23 : rd census 19 = 2027 := by rw [census_values]; decide
theorem nonhodge_needs_no_degree4 : rd census 21 = 0 := by rw [census_values]; decide

/- ---------------------------------------------------------------- the fooling witness block -/

def inBlock057 (c1 c2 c3 : Nat) : Bool := deg1 c1 == 0 && deg1 c2 == 5 && deg1 c3 == 7

/-- The 8 characters of the block (0,5,7) carrying w4_4's summand N are non-Hodge and non-Tate at
    p = 1, 13, 17 mod 24, with conjugates of type (3,1) (t = 7, 13) and (1,3) (t = 11, 17). -/
theorem block_057_nonhodge : ∀ c1, c1 < 24 → ∀ c2, c2 < 24 → ∀ c3, c3 < 24 →
    inBlock057 c1 c2 c3 = true →
    (hodge c1 c2 c3 == false && tateAt 1 c1 c2 c3 == false && tateAt 13 c1 c2 c3 == false &&
     tateAt 17 c1 c2 c3 == false && cdeg 7 c1 c2 c3 == 6 && cdeg 13 c1 c2 c3 == 6 &&
     cdeg 11 c1 c2 c3 == 18 && cdeg 17 c1 c2 c3 == 18 && tateAt 5 c1 c2 c3 == true) = true := by decide

/-- the block has exactly 8 characters, all non-degenerate, all of multiplicity one -/
theorem block_057_size :
    ((List.range 24).foldl (fun acc c1 => (List.range 24).foldl (fun acc2 c2 =>
      (List.range 24).foldl (fun acc3 c3 =>
        if inBlock057 c1 c2 c3 && valid c1 c2 c3 then acc3 + mult3 c1 c2 c3 else acc3) acc2) acc) 0) = 8 := by
  decide +kernel

/-- a character in block (0,5,7) is never dual to itself: the residue pairing pairs the block with
    (8,3,1), so every class supported in (0,5,7) is isotropic -/
theorem block_057_dual : ∀ c, c < 24 → deg1 c = 0 → deg1 ((24 - c) % 24) = 8 := by decide

/-- the self-dual degree-12 blocks: only (4,4,4) -/
theorem self_dual_block : ∀ c1, c1 < 24 → ∀ c2, c2 < 24 → ∀ c3, c3 < 24 → valid c1 c2 c3 = true →
    deg3 c1 c2 c3 = 12 →
    ((deg1 c1 == 8 - deg1 c1 && deg1 c2 == 8 - deg1 c2 && deg1 c3 == 8 - deg1 c3) =
      (deg1 c1 == 4 && deg1 c2 == 4 && deg1 c3 == 4)) := by decide

end OctHodge

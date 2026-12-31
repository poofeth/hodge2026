/- Five implication steps. Inputs about geometry are explicit. The stock
   files construct the linear flags and the affine coefficient tuple. -/
namespace GoelInterfaces
universe u
variable {X Y D E I K V G H : Type u}

theorem separate [DecidableEq X] (x y : X) (b a s : Nat) (ha : 0 < a)
    (positive : s = b + a) (miss : x ≠ y → s = b) : x = y := by
  apply Decidable.byContradiction
  intro ne
  have h : b < s := positive.symm ▸ Nat.lt_add_of_pos_right ha
  exact Nat.lt_irrefl b ((miss ne) ▸ h)

theorem pull (j : Y → X) (c : X → D) (t : X → E) (u : D) (w : E)
    (Hodge : X → Prop) (S : Y → Prop) (z : Y) (hz : S z)
    (lift : ∀ y, S y → Hodge (j y))
    (dr : Y → D) (et : Y → E) (dn : ∀ y, c (j y) = dr y) (en : ∀ y, t (j y) = et y)
    (d : dr z = u) (e : et z = w) (inj : ∀ a b, c a = c b → a = b) :
    ∃ x, Hodge x ∧ c x = u ∧ t x = w ∧ ∀ a, c a = u → a = x := by
  have b := (dn z).trans d
  exact ⟨j z,lift z hz,b,(en z).trans e,fun a h => inj a _ (h.trans b.symm)⟩

-- Only the de Rham side needs a projector on the comparison space.
theorem retract (inc : X → Y) (back : Y → X) (c : Y → D) (p : D → D)
    (inj : ∀ x y, c x = c y → x = y) (comm : ∀ y, c (inc (back y)) = p (c y))
    (z : Y) (hz : p (c z) = c z) (t : I → Y → E) (w : I → E)
    (all : ∀ i, t i z = w i) : ∃ x, inc x = z ∧ ∀ i, t i (inc x) = w i := by
  have e := inj _ _ ((comm z).trans hz)
  exact ⟨back z,e,fun i => (congrArg (t i) e).trans (all i)⟩

-- A finite tuple gives a bound on an orbit when stabilizers agree.
theorem cover (component : G → X) (tuple : G → Y)
    (stab : ∀ g h, tuple g = tuple h → component g = component h)
    (list : I → G) (finite : ∀ g, ∃ i, tuple (list i) = tuple g) :
    ∀ g, ∃ i, component (list i) = component g := by
  intro g
  obtain ⟨i,h⟩ := finite g
  exact ⟨i,stab _ _ h⟩

def fixes (act : G → X → X) (s : X → Prop) (g : G) :=
  ∀ x, s x → act g x = x

theorem conjugate (a : G → X → X) (b : H → Y → Y)
    (s : X → Prop) (t : Y → Prop) (f : X → Y) (F : G → H)
    (inj : ∀ x x', f x = f x' → x = x')
    (equiv : ∀ g x, b (F g) (f x) = f (a g x))
    (on : ∀ x, s x → t (f x)) (onto : ∀ y, t y → ∃ x, s x ∧ y = f x)
    (g : G) : fixes a s g ↔ fixes b t (F g) := by
  constructor
  · intro h y hy
    obtain ⟨x,hx,rfl⟩ := onto y hy
    exact (equiv g x).trans (congrArg f (h x hx))
  · intro h x hx
    exact inj _ _ ((equiv g x).symm.trans (h _ (on x hx)))

-- Derivation of the linear hull by finite sums and scalar multiples.
inductive Span (add : V → V → V) (scale : K → V → V) (z : V) (s : V → Prop) :
    V → Prop where
  | zero : Span add scale z s z
  | gen : ∀ v, s v → Span add scale z s v
  | sum : ∀ x y, Span add scale z s x → Span add scale z s y → Span add scale z s (add x y)
  | mul : ∀ c x, Span add scale z s x → Span add scale z s (scale c x)

variable (add : V → V → V) (scale : K → V → V) (z : V)

theorem enlarge (s t : V → Prop) (h : ∀ x, s x → Span add scale z t x)
    (x) (hx : Span add scale z s x) : Span add scale z t x := by
  induction hx with
  | zero => exact .zero
  | gen v hv => exact h v hv
  | sum a b _ _ ha hb => exact .sum a b ha hb
  | mul c a _ ha => exact .mul c a ha

def active (v : I → V) (jump : I → Nat) (r : Nat) (x : V) :=
  ∃ i, r ≤ jump i ∧ x = v i

def lines (v : I → V) (jump : I → Nat) (r : Nat) (x : V) :=
  ∃ i, r ≤ jump i ∧ Span add scale z (fun y => y = v i) x

theorem reconstruct (v : I → V) (jump : I → Nat) (r : Nat) (x : V) :
    Span add scale z (active v jump r) x ↔
      Span add scale z (lines add scale z v jump r) x := by
  constructor
  · apply enlarge
    rintro _ ⟨i,h,rfl⟩
    exact .gen _ ⟨i,h,.gen _ rfl⟩
  · apply enlarge
    rintro y ⟨i,h,hy⟩
    exact enlarge add scale z _ _ (fun w e => .gen w ⟨i,h,e⟩) _ hy

def f (b : Bool) : Nat := Bool.casesOn b 2 7
def j (b : Bool) : Nat := Bool.casesOn b 1 3

theorem flagWitness :
    ¬active f j 2 2 ∧ active f j 2 7 ∧
    Span Nat.add Nat.mul 0 (lines Nat.add Nat.mul 0 f j 2) 21 := by
  refine ⟨?_,⟨true,by decide,rfl⟩,?_⟩
  · rintro ⟨i,h,e⟩
    cases i
    · exact (by decide : ¬ 2 ≤ j false) h
    · exact (by decide : (2:Nat) ≠ f true) e
  · exact .mul 3 7 (.gen 7 ⟨true,by decide,.gen _ rfl⟩)

theorem flagExclusion : ¬Span Nat.add Nat.mul 0 (active f j 4) 7 := by
  have hh (x : Nat) (h : Span Nat.add Nat.mul 0 (active f j 4) x) : x = 0 := by
    induction h with
    | zero => rfl
    | gen w hw =>
      obtain ⟨i,hi,_⟩ := hw
      cases i
      · exact False.elim ((by decide : ¬4 ≤ j false) hi)
      · exact False.elim ((by decide : ¬4 ≤ j true) hi)
    | sum a b _ _ ha hb => rw [ha,hb]
    | mul c a _ ha => rw [ha]; rfl
  exact fun h => (by decide : (7:Nat) ≠ 0) (hh _ h)

def flip (g x : Bool) := Bool.xor g x
theorem stabilizerWitness :
    fixes flip (fun v => v = true) false ∧ ¬ fixes flip (fun v => v = false) true ∧
    (fixes flip (fun v => v = true) true ↔ fixes flip (fun v => v = false) true) := by
  refine ⟨fun x h => ?_,fun h => (by decide : flip true false ≠ false) (h false rfl),?_⟩
  · rw [h]; rfl
  · apply conjugate _ _ _ _ Bool.not id _ _ _ _ true
    · intro x y h; cases x <;> cases y <;> cases h <;> rfl
    · intro g x; cases g <;> cases x <;> rfl
    · intro x h; rw [h]; rfl
    · intro y h; exact ⟨true,rfl,h⟩
end GoelInterfaces

/- Contravariant factorization in the split coordinates of Milne's character
   square. The stock companion constructs the two sections from the CM types
   and proves additivity of the point maps. No function extensionality here. -/
namespace CharacterPullback
universe u
variable {T S L P A : Type u}

structure Chart (T S L P : Type u) where
  cm : T → S
  lef : T → L
  norm : S → P
  weil : L → P
  commute : ∀ t, weil (lef t) = norm (cm t)
  liftS : S → T
  liftP : P → L
  sectionS : ∀ s, cm (liftS s) = s
  fibres : ∀ s, lef (liftS s) = liftP (norm s)

def Factors {B : Type u} (q : T → B) (x : T → A) : Prop :=
  ∃ y : B → A, ∀ t, x t = y (q t)

def frob (c : Chart T S L P) (t : T) := c.norm (c.cm t)

theorem intersection (c : Chart T S L P) (x : T → A) :
    Factors (frob c) x ↔ Factors c.lef x ∧ Factors c.cm x := by
  constructor
  · intro hx
    obtain ⟨z,h⟩ := hx
    exact ⟨⟨fun l => z (c.weil l), fun t => (h t).trans (congrArg z (c.commute t).symm)⟩,
      ⟨fun s => z (c.norm s),h⟩⟩
  · intro hx
    obtain ⟨⟨l,hl⟩,⟨s,hs⟩⟩ := hx
    refine ⟨fun p => l (c.liftP p), ?_⟩
    intro t
    calc
      x t = s (c.cm t) := hs t
      _ = s (c.cm (c.liftS (c.cm t))) := congrArg s (c.sectionS _).symm
      _ = x (c.liftS (c.cm t)) := (hs _).symm
      _ = l (c.lef (c.liftS (c.cm t))) := hl _
      _ = l (c.liftP (frob c t)) := congrArg l (c.fibres _)

-- G lies in S once it fixes the specialized CM cycle tests.
theorem p_eq_g {H : Type u} (c : Chart T S L P) (G : (T → A) → Prop)
    (Hodge Cycle : H → Prop) (fixed : (T → A) → H → Prop)
    (hc : ∀ v, Hodge v → Cycle v)
    (cut : ∀ x, (∀ v, Hodge v → fixed x v) → Factors c.cm x)
    (specialize : ∀ x, G x → ∀ v, Cycle v → fixed x v)
    (algebraic : ∀ x, G x → Factors c.lef x)
    (frobenius : ∀ x, Factors (frob c) x → G x)
    (x : T → A) : Factors (frob c) x ↔ G x := by
  refine ⟨frobenius x,fun h => (intersection c x).mpr ⟨algebraic x h,cut x ?_⟩⟩
  exact fun v hv => specialize x h v (hc v hv)

-- A compatible family lies on P at every level if it does on a cofinal set.
theorem cofinal {I : Type} (le : I → I → Prop) (good : I → Prop)
    (refineTo : ∀ i, ∃ j, le i j ∧ good j)
    (onP onL onS : I → Prop)
    (down : ∀ i j, le i j → onP j → onP i)
    (localEq : ∀ i, good i → onL i → onS i → onP i)
    (hl : ∀ i, onL i) (hs : ∀ i, onS i) : ∀ i, onP i := by
  intro i
  obtain ⟨j,h,g⟩ := refineTo i
  exact down i j h (localEq j g (hl j) (hs j))

-- Evaluating actual integer block sums in a split model.
abbrev Serre := List (List Int) × Int
abbrev Weil := List Int × Int

def normZ (s : Serre) : Weil := (s.1.map (fun xs => xs.foldl Int.add 0), s.2)

def grid : Chart (Serre × Int) Serre (Weil × Int) Weil where
  cm := Prod.fst
  lef t := (normZ t.1,t.2)
  norm := normZ
  weil := Prod.fst
  commute _ := rfl
  liftS s := (s,0)
  liftP p := (p,0)
  sectionS _ := rfl
  fibres _ := rfl

def a : Serre × Int := (([[2,-1,0],[0,1,2]],1),0)
def b : Serre × Int := (([[1,0,0],[2,1,0]],1),0)
def c : Serre × Int := (a.1,1)

theorem distinctKernels :
    frob grid a = ([1,3],1) ∧ grid.lef a = grid.lef b ∧ grid.cm a ≠ grid.cm b ∧
    grid.cm a = grid.cm c ∧ grid.lef a ≠ grid.lef c :=
  ⟨rfl,rfl,by decide,rfl,by decide⟩

theorem strict :
    (∃ x : Serre × Int → Int, Factors grid.lef x ∧ ¬Factors (frob grid) x) ∧
    (∃ y : Serre × Int → Serre, Factors grid.cm y ∧ ¬Factors (frob grid) y) := by
  constructor
  · refine ⟨Prod.snd,⟨Prod.snd,fun _ => rfl⟩,?_⟩
    rintro ⟨f,h⟩
    have e : (0 : Int) = 1 := (h a).trans (h c).symm
    cases e
  · refine ⟨Prod.fst,⟨id,fun _ => rfl⟩,?_⟩
    rintro ⟨f,h⟩
    exact distinctKernels.2.2.1 ((h a).trans (h b).symm)
end CharacterPullback

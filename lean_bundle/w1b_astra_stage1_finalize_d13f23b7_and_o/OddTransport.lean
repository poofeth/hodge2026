/- Pointwise stabilizers, arrows between fibres and a normalized line.
   Sigma and Place can be arbitrary sets. No inference from a character. -/
namespace OddTransport
universe u
variable {V W K G : Type u}
def Pointwise (act : G → V → V) (H : V → Prop) (g : G) :=
  ∀ x, H x → act g x = x

def Normal (act : G → V → V) (H : V → Prop) (R : V → V) :=
  ∀ g, Pointwise act H g → ∃ h, Pointwise act H h ∧ ∀ x, R (act g x) = act h (R x)

theorem torsor (act : G → V → V) (H : V → Prop) (f g : V → W)
    (diff : ∃ t, Pointwise act H t ∧ ∀ x, g x = f (act t x))
    (v : V) (hv : H v) : g v = f v := by
  obtain ⟨t,ht,e⟩ := diff
  exact (e v).trans (congrArg f (ht v hv))

theorem inside (act : G → V → V) (H : V → Prop)
    (f g : V → V) (v : V) (hv : H v) (bad : g v ≠ f v) :
    ¬ ∃ t, Pointwise act H t ∧ ∀ x, g x = f (act t x) :=
  fun h => bad (torsor act H f g h v hv)

theorem fixed_error (act : G → V → V) (sub : V → V → V)
    (linear : ∀ g x y, act g (sub x y) = sub (act g x) (act g y))
    (H : G → Prop) (v w : V)
    (hv : ∀ g, H g → act g v = v) (hw : ∀ g, H g → act g w = w) :
    ∀ g, H g → act g (sub v w) = sub v w := by
  intro g h
  rw [linear,hv g h,hw g h]

-- A point belongs to the line through (one,v).
def Graph (one : K) (smul : K → V → V) (v : V) (p : K × V) :=
  ∃ c, p = (c,smul c v) ∧ p.1 = one

theorem normalized (one : K) (smul : K → V → V) (law : ∀ v, smul one v = v)
    (v w : V) : Graph one smul v (one,w) ↔ w = v := by
  constructor
  · rintro ⟨c,h,_⟩
    have ec : one = c := congrArg Prod.fst h
    have ew : w = smul c v := congrArg Prod.snd h
    rw [ew,← ec,law]
  · intro h
    refine ⟨one,?_,rfl⟩
    rw [law,h]

-- Natural endomorphisms propagate a marked value without a new test.
theorem propagate (F : V → W) (A : V → V) (B : W → W)
    (comm : ∀ x, F (A x) = B (F x)) (x : V) (y : W) (h : F x = y) :
    F (A x) = B y := (comm x).trans (congrArg B h)

theorem simultaneous {Sigma Place X D : Type u}
    (one : K) (smul : K → V → V) (law : ∀ v, smul one v = v)
    (comp : Sigma → Place → X → V) (c : Sigma → X → D)
    (inj : ∀ s x y, c s x = c s y → x = y)
    (target : Sigma → D) (transport : Sigma → Place → V)
    (w : Sigma → X) (hdr : ∀ s, c s (w s) = target s)
    (lines : ∀ s l, ∃ y, c s y = target s ∧
      Graph one smul (comp s l y) (one,transport s l)) :
    ∀ s l, comp s l (w s) = transport s l := by
  intro s l
  obtain ⟨y,h,g⟩ := lines s l
  rw [inj s _ _ ((hdr s).trans h.symm)]
  exact ((normalized one smul law _ _).mp g).symm

abbrev V2 := Int × Int
def sign (u : Bool) (x : Int) : Int := Bool.casesOn u x (-x)
def action (g : Bool × Bool) (x : V2) : V2 := (sign g.1 x.1,sign g.2 x.2)
def trivialPart (x : V2) : Prop := x.2 = 0
def marked : V2 := (1,0)
def change := action (true,true)
def loop := action (false,true)

theorem central (g : Bool × Bool) (x : V2) :
    change (action g x) = action g (change x) := by
  obtain ⟨a,b⟩ := g
  cases a <;> cases b <;> rfl

theorem normalizer : Normal action trivialPart change :=
  fun g h => ⟨g,h,central g⟩

theorem moving :
    trivialPart marked ∧ Pointwise action trivialPart (false,true) ∧
    loop marked = marked ∧ loop (change marked) = change marked ∧
    change marked ≠ marked ∧ ¬Pointwise action trivialPart (true,true) := by
  have bad : change marked ≠ marked := by decide
  refine ⟨rfl,?_,rfl,rfl,bad,fun h => bad (h marked rfl)⟩
  intro x h
  obtain ⟨a,b⟩ := x
  change b = 0 at h
  rw [h]
  rfl

def scale (n : Int) (v : V2) : V2 := (n*v.1,n*v.2)
theorem markedLine :
    change marked = scale (-1) marked ∧
    Graph (1 : Int) scale marked (1,marked) ∧
    ¬Graph (1 : Int) scale marked (1,change marked) := by
  refine ⟨rfl,⟨1,rfl,rfl⟩,?_⟩
  rintro ⟨n,h,_⟩
  have e : (1 : Int) = n := congrArg Prod.fst h
  rw [← e] at h
  exact moving.2.2.2.2.1 (congrArg Prod.snd h)

-- Two objects and two places. The unit of the sign group is false.
def scalar (s : Bool) (v : V2) := action (s,s) v
def compare (s l : Bool) := action (s,l)
def output (s : Bool) : V2 := (sign s 2,3)
def arrow (_ l : Bool) : V2 := (2,sign l 3)

theorem nonempty : ∀ s l, compare s l (output s) = arrow s l := by
  apply simultaneous false scalar (fun _ => rfl) compare (fun _ => id)
    (fun _ _ _ e => e) output arrow output (fun _ => rfl)
  intro s l
  refine ⟨output s,rfl,false,?_,rfl⟩
  cases s <;> cases l <;> rfl

theorem distinctValues : output true ≠ output false ∧ arrow true true ≠ arrow true false :=
  ⟨by decide,by decide⟩
end OddTransport

/- Oriented top coefficient in the split four-dimensional chart.
   The equality for mixed divisors needs singularity of all sums. -/
namespace WeilSquare

structure Plane (R : Type) where
  a : R
  b : R
  c : R
  d : R

class Laws (R : Type) [Zero R] [Add R] [Mul R] [Neg R] [OfNat R 2] : Prop where
  assoc : ∀ a b c : R, a + b + c = a + (b + c)
  comm : ∀ a b : R, a + b = b + a
  mulComm : ∀ a b : R, a * b = b * a
  dist : ∀ a b c : R, a * (b + c) = a * b + a * c
  negAdd : ∀ a b : R, -(a + b) = -a + -b
  negNeg : ∀ a : R, - -a = a
  addZero : ∀ a : R, a + 0 = a
  negZero : -(0 : R) = 0
  twice : ∀ a : R, -2 * a = -(a + a)
  noTwo : ∀ a : R, a + a = 0 → a = 0

variable {R : Type} [Zero R] [Add R] [Mul R] [Neg R] [OfNat R 2] [Laws R]

def plus (x y : Plane R) : Plane R := ⟨x.a+y.a, x.b+y.b, x.c+y.c, x.d+y.d⟩
def det (x : Plane R) := x.a*x.d + -(x.b*x.c)
-- Row one from x, row two from y. Moving the first w past the second z costs a sign.
def term (x y : Plane R) := x.b*y.c + -(x.a*y.d)
def pair (x y : Plane R) := term x y + term y x

open Laws
theorem diagonal (x : Plane R) : term x x = -det x := by
  unfold term det
  rw [negAdd, negNeg, comm]

theorem square (x : Plane R) : pair x x = -2 * det x := by
  unfold pair
  rw [diagonal, twice, negAdd]

theorem shuffle (a b c d : R) : a+b+(c+d) = a+c+(b+d) := by
  rw [assoc a, ← assoc b, comm b c, assoc c, ← assoc a]

theorem addRight (x y z : Plane R) : term x (plus y z) = term x y + term x z := by
  change x.b*(y.c+z.c) + -(x.a*(y.d+z.d)) = _
  rw [dist, dist, negAdd, shuffle]
  rfl

theorem addLeft (x y z : Plane R) : term (plus x y) z = term x z + term y z := by
  change (x.b+y.b)*z.c + -((x.a+y.a)*z.d) = _
  rw [mulComm, mulComm (x.a+y.a), dist, dist, negAdd, shuffle]
  unfold term
  rw [mulComm z.c x.b, mulComm z.c y.b, mulComm z.d x.a, mulComm z.d y.a]

theorem polar (x y : Plane R) :
    -det (plus x y) = -det x + (pair x y + -det y) := by
  rw [← diagonal, addLeft, addRight, addRight, diagonal, diagonal, assoc, ← assoc (term x y)]
  rfl

theorem singularPair (x y : Plane R) (hx : det x = 0) (hy : det y = 0)
    (hs : det (plus x y) = 0) : pair x y = 0 := by
  have h := polar x y
  rw [hx, hy, hs, negZero, addZero, comm, addZero] at h
  exact h.symm

theorem regularSquare (x : Plane R) (h : det x ≠ 0) : pair x x ≠ 0 := by
  intro e
  have ht := noTwo (term x x) e
  rw [diagonal] at ht
  have hh := congrArg (fun t : R => -t) ht
  exact h ((negNeg _).symm.trans (hh.trans negZero))

-- E acts on the reduction. End may be a noncommutative ring.
def U {E End : Type} [Mul End] (act : E → End) (bar : E → E) (dagger : End → End)
    (u : End) : Prop := dagger u = u ∧ ∀ e, u * act e = act (bar e) * u

def UnitAt {End : Type} [Mul End] [One End] (x : End) : Prop :=
  ∃ y : End, x*y = 1 ∧ y*x = 1

-- Hypotheses identify the actual restrictions of symmetric divisors.
theorem caseA {E End : Type} [Mul End] [One End] [Add End]
    (act : E → End) (bar : E → E) (dagger proj : End → End) (B : End → Plane R)
    (restricts : ∀ t, dagger t = t → U act bar dagger (proj t) ∧ B (proj t) = B t)
    (closed : ∀ u v, U act bar dagger u → U act bar dagger v → U act bar dagger (u+v))
    (linear : ∀ u v, B (u+v) = plus (B u) (B v))
    (reflect : ∀ u, U act bar dagger u → ¬UnitAt u → det (B u) = 0)
    (sing : ∀ u, U act bar dagger u → ¬UnitAt u)
    (x y : End) (hx : dagger x = x) (hy : dagger y = y) : pair (B x) (B y) = 0 := by
  have a := restricts x hx
  have b := restricts y hy
  have zero := fun u h => reflect u h (sing u h)
  rw [← a.2, ← b.2]
  exact singularPair _ _ (zero _ a.1) (zero _ b.1)
    ((congrArg det (linear _ _)).symm.trans (zero _ (closed _ _ a.1 b.1)))

-- Three elements suffice to witness all the displayed coefficient laws.
inductive K where | z | p | m
open K
def pick (x a b c : K) := K.casesOn (motive := fun _ => K) x a b c
def ka (x y : K) := pick x y (pick y p m z) (pick y m z p)
def km (x y : K) := pick x z y (pick y z m p)
instance : Zero K := ⟨z⟩
instance : Add K := ⟨ka⟩
instance : Mul K := ⟨km⟩
instance : Neg K := ⟨km m⟩
instance : OfNat K 2 := ⟨m⟩
instance : One K := ⟨p⟩
instance : Laws K where
  assoc a b c := by cases a <;> cases b <;> cases c <;> rfl
  comm a b := by cases a <;> cases b <;> rfl
  mulComm a b := by cases a <;> cases b <;> rfl
  dist a b c := by cases a <;> cases b <;> cases c <;> rfl
  negAdd a b := by cases a <;> cases b <;> rfl
  negNeg a := by cases a <;> rfl
  addZero a := by cases a <;> rfl
  negZero := rfl
  twice a := by cases a <;> rfl
  noTwo a h := by cases a <;> first | rfl | cases h

def row (a b : K) : Plane K := ⟨a,b,z,z⟩
theorem rowZero (a b : K) : det (row a b) = 0 := by
  cases a <;> cases b <;> rfl

theorem bothCases :
    (∀ a b c d, pair (row a b) (row c d) = z) ∧
    pair (Plane.mk p z z p) (Plane.mk p z z p) ≠ z ∧
    pair (row p z) (Plane.mk z z z p) ≠ z := by
  refine ⟨?_, fun h => ?_, fun h => ?_⟩
  · intro a b c d
    exact singularPair _ _ (rowZero _ _) (rowZero _ _) (rowZero (a+c) (b+d))
  · cases h
  · cases h

theorem nontrivialU : U (fun x : K => x) id id (p : K) ∧ UnitAt (p : K) :=
  ⟨⟨rfl, fun _ => mulComm _ _⟩, p, rfl, rfl⟩

-- A nonzero Case A in the product M₂(F₃) × F₉. A copy of F₉ acts
-- on both factors, by the regular representation and by scalars.
-- The scalar factor kills every possible unit in U.
structure End3 where
  a : K
  b : K
  c : K
  d : K
  x : K
  y : K

instance : One End3 := ⟨⟨p,z,z,p,p,z⟩⟩
instance : Add End3 := ⟨fun u v =>
  ⟨u.a+v.a,u.b+v.b,u.c+v.c,u.d+v.d,u.x+v.x,u.y+v.y⟩⟩
instance : Mul End3 := ⟨fun u v =>
  ⟨u.a*v.a+u.b*v.c,u.a*v.b+u.b*v.d,u.c*v.a+u.d*v.c,u.c*v.b+u.d*v.d,
   u.x*v.x + -(u.y*v.y),u.x*v.y+u.y*v.x⟩⟩

def act (e : K × K) : End3 := ⟨e.1,-e.2,e.2,e.1,e.1,e.2⟩
def bar (e : K × K) : K × K := (e.1,-e.2)
def adj (u : End3) : End3 := ⟨u.a,u.c,u.b,u.d,u.x,-u.y⟩
def anti (a b : K) : End3 := ⟨a,b,b,-a,z,z⟩
def block (u : End3) : Plane K := row (u.a + -u.d) (u.b+u.c)
def project (u : End3) := anti (-(u.a + -u.d)) (-(u.b+u.c))

theorem member (a b : K) : U act bar adj (anti a b) := by
  refine ⟨rfl,?_⟩
  rintro ⟨x,y⟩
  cases a <;> cases b <;> cases x <;> cases y <;> rfl

theorem normal (u : End3) (h : U act bar adj u) : u = anti u.a u.b := by
  obtain ⟨a,b,c,d,x,y⟩ := u
  have hb : c = b := congrArg End3.b h.1
  have hy : -y = y := congrArg End3.y h.1
  have hi := h.2 (z,p)
  have hd := congrArg End3.b hi
  change a*m+b*z = z*b+p*d at hd
  have hx := congrArg End3.y hi
  change x*p+y*z = z*y+m*x at hx
  have eu : x = z := by cases x <;> cases y <;> first | rfl | cases hx
  have ev : y = z := by cases y <;> first | rfl | cases hy
  have ed : d = -a := by
    rw [show b*z = z from by cases b <;> rfl] at hd
    exact hd.symm.trans (addZero _)
  rw [hb,eu,ev,ed]
  rfl

theorem noUnit (u : End3) (h : U act bar adj u) : ¬ UnitAt u := by
  rw [normal u h]
  rintro ⟨v,q,_⟩
  have f : z = p := congrArg End3.x q
  cases f

theorem restricts (u : End3) (_ : adj u = u) :
    U act bar adj (project u) ∧ block (project u) = block u := by
  refine ⟨member _ _,?_⟩
  unfold block project anti
  dsimp only
  generalize u.a + -u.d = a
  generalize u.b + u.c = b
  cases a <;> cases b <;> rfl

theorem closed (u v : End3) (h : U act bar adj u) (g : U act bar adj v) :
    U act bar adj (u+v) := by
  rw [normal u h,normal v g]
  have eq : anti u.a u.b + anti v.a v.b = anti (u.a+v.a) (u.b+v.b) := by
    unfold anti
    rw [negAdd]
    rfl
  exact eq.symm ▸ member _ _

theorem blockAdd (u v : End3) : block (u+v) = plus (block u) (block v) := by
  change row (u.a+v.a + -(u.d+v.d)) (u.b+v.b+(u.c+v.c)) = _
  rw [negAdd,shuffle,shuffle u.b]
  rfl

theorem instantiated (u v : End3) (hu : adj u = u) (hv : adj v = v) :
    pair (block u) (block v) = z :=
  caseA act bar adj project block restricts closed blockAdd
    (fun _ _ _ => rowZero _ _) noUnit u v hu hv

theorem activeSingular :
    U act bar adj (anti p z) ∧ ¬UnitAt (anti p z) ∧
    block (anti p z) ≠ row z z ∧ pair (block (anti p z)) (block (anti z p)) = z := by
  refine ⟨member _ _,noUnit _ (member _ _),?_,instantiated _ _ rfl rfl⟩
  intro h
  have t : m = z := congrArg Plane.a h
  cases t
end WeilSquare

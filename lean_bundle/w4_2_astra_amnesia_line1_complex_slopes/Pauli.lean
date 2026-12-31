/- The five-letter tensor basis from the locked input. An E sends the
   first coordinate vector to the negative of the second one. -/
namespace Pauli

inductive Letter where
 | I | X | Z | E
open Letter

def step : Letter → Bool → Bool × Bool
 | I, t => (t,false)
 | X, t => (!t,false)
 | Z, t => (t,t)
 | E, t => (!t,!t)

def times : Letter → Letter → Letter × Bool
 | I, t => (t,false)
 | X, I => (X,false)
 | X, X => (I,false)
 | X, Z => (E,true)
 | X, E => (Z,true)
 | Z, I => (Z,false)
 | Z, X => (E,false)
 | Z, Z => (I,false)
 | Z, E => (X,false)
 | E, I => (E,false)
 | E, X => (Z,false)
 | E, Z => (X,true)
 | E, E => (I,true)

theorem one_slot (a b : Letter) (t : Bool) :
    (step (times a b).1 t).1 = (step a (step b t).1).1 ∧
    ((step (times a b).1 t).2 ^^ (times a b).2) =
      ((step a (step b t).1).2 ^^ (step b t).2) := by
  cases a <;> cases b <;> cases t <;> exact ⟨rfl,rfl⟩

structure Word where
  a : Letter
  b : Letter
  c : Letter
  d : Letter
  e : Letter
  s : Bool

def eval (u : Word) (i : Bool × Bool × Bool × Bool × Bool) :=
  let a := step u.a i.1
  let b := step u.b i.2.1
  let c := step u.c i.2.2.1
  let d := step u.d i.2.2.2.1
  let e := step u.e i.2.2.2.2
  (a.1, b.1, c.1, d.1, e.1, u.s ^^ a.2 ^^ b.2 ^^ c.2 ^^ d.2 ^^ e.2)

def mul (u v : Word) : Word :=
  let a := times u.a v.a
  let b := times u.b v.b
  let c := times u.c v.c
  let d := times u.d v.d
  let e := times u.e v.e
  ⟨a.1, b.1, c.1, d.1, e.1, u.s ^^ v.s ^^ a.2 ^^ b.2 ^^ c.2 ^^ d.2 ^^ e.2⟩

def neg (w : Word) : Word := {w with s := !w.s}

def code : Letter → Nat
 | I => 0
 | X => 1
 | Z => 2
 | E => 3

def same (x y : Word) : Bool :=
  code x.a == code y.a && code x.b == code y.b && code x.c == code y.c &&
    code x.d == code y.d && code x.e == code y.e && x.s == y.s

def one : Word := ⟨I,I,I,I,I,false⟩
def psi : Word := ⟨E,I,I,I,I,false⟩
def j0 : Word := ⟨X,E,I,I,I,false⟩
def j1 : Word := ⟨Z,E,I,I,I,false⟩
def j2 : Word := ⟨E,I,I,I,E,false⟩
def j3 : Word := ⟨E,I,I,E,X,false⟩
def j4 : Word := ⟨E,I,X,E,Z,false⟩
def j5 : Word := ⟨E,I,Z,E,Z,false⟩
def j6 : Word := ⟨E,I,E,I,Z,false⟩
def j7 : Word := ⟨E,I,E,X,X,false⟩
def j8 : Word := ⟨E,I,E,Z,X,false⟩
def r1 : Word := ⟨I,E,I,I,I,false⟩
def r2 : Word := ⟨E,X,I,I,I,false⟩

def allJ : List Word := [j0,j1,j2,j3,j4,j5,j6,j7,j8]
def ordered : List Word → Word
 | [] => one
 | x :: xs => mul x (ordered xs)
def commute (x y : Word) : Bool := same (mul x y) (mul y x)
def anti (x y : Word) : Bool := same (mul x y) (neg (mul y x))
def pairwise : List Word → Bool
 | [] => true
 | x :: xs => xs.all (anti x) && pairwise xs

set_option maxRecDepth 4000
set_option maxHeartbeats 2000000

theorem input_volume : ordered allJ = one := rfl
theorem input_complex : mul j0 j1 = psi := rfl
theorem squares :
    mul j0 j0 = neg one ∧ mul j1 j1 = neg one ∧
    [j2,j3,j4,j5,j6,j7,j8].all (fun j => same (mul j j) one) = true :=
  ⟨rfl,rfl,rfl⟩

theorem clifford : pairwise allJ = true := rfl

def a : Word := ordered [j0,j1,j2,r1]
def b : Word := ordered [j3,j4,j5,r2]

theorem quaternion :
    allJ.all (fun j => commute r1 j && commute r2 j) = true ∧
    mul r1 r1 = neg one ∧ mul r2 r2 = neg one ∧ mul r1 r2 = neg (mul r2 r1) :=
  ⟨rfl,rfl,rfl,rfl⟩

theorem commuting_projectors :
    mul a b = mul b a ∧ mul a a = one ∧ mul b b = one ∧
    mul psi a = mul a psi ∧ mul psi b = mul b psi :=
  ⟨rfl,rfl,rfl,rfl,rfl⟩


def absTraceLetter : Letter → Nat
 | I => 2
 | X => 0
 | Z => 0
 | E => 0

def absTrace (w : Word) : Nat :=
  absTraceLetter w.a * absTraceLetter w.b * absTraceLetter w.c *
  absTraceLetter w.d * absTraceLetter w.e

theorem joint_rank :
    absTrace one = 4*8 ∧ absTrace a = 0 ∧ absTrace b = 0 ∧
    absTrace (mul a b) = 0 ∧ absTrace j8 = 0 := ⟨rfl,rfl,rfl,rfl,rfl⟩

theorem common_isotropy : allJ.all (fun j => anti j a || anti j b) = true := rfl
theorem sharp_control : [j0,j1,j2,j3,j4,j5,j6,j7].all (anti j8) = true := rfl

/- In the projector estimate the common-compression identity gives
   12 d^2 ≤ 96 d, where d is the real dimension. -/
theorem dimension {d : Nat} (h : (12*d)*d ≤ 96*d) : d ≤ 8 := by
  cases d with
  | zero => exact Nat.zero_le _
  | succ t =>
    have p : 0 < t+1 := Nat.succ_pos _
    rw [Nat.mul_comm (12*(t+1)), Nat.mul_comm 96] at h
    have j : 12*(t+1) ≤ 12*8 := Nat.le_of_mul_le_mul_left h p
    exact Nat.le_of_mul_le_mul_left j (by decide)


/- Eight rational blocks for the sharp five-form control. -/
def c : Word := ⟨I,I,X,I,I,false⟩
def d : Word := ⟨I,E,I,X,E,false⟩
def e : Word := ⟨E,X,I,Z,E,false⟩

theorem split_three :
    mul c d = mul d c ∧ mul c e = mul e c ∧ mul d e = mul e d ∧
    mul c c = one ∧ mul d d = one ∧ mul e e = one :=
  ⟨rfl,rfl,rfl,rfl,rfl,rfl⟩

theorem split_traces :
    [c,d,e,mul c d,mul c e,mul d e,mul (mul c d) e].all
      (fun t => absTrace t == 0) = true := rfl

theorem split_first_five :
    [psi,j0,j1,j2,j3,j4].all
      (fun t => commute t c && commute t d && commute t e) = true := rfl

end Pauli
#print axioms Pauli.one_slot
#print axioms Pauli.input_volume
#print axioms Pauli.input_complex
#print axioms Pauli.squares
#print axioms Pauli.clifford
#print axioms Pauli.quaternion
#print axioms Pauli.commuting_projectors
#print axioms Pauli.joint_rank
#print axioms Pauli.common_isotropy
#print axioms Pauli.sharp_control
#print axioms Pauli.dimension
#print axioms Pauli.absTraceLetter
#print axioms Pauli.absTrace
#print axioms Pauli.split_three
#print axioms Pauli.split_traces
#print axioms Pauli.split_first_five

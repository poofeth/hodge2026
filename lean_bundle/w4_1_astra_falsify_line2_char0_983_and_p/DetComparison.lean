prelude
noncomputable section
namespace DetComparison
/- Top-degree comparison for two chain maps into a resolution.
   All source and target objects of the morphisms are indexed explicitly.
   Positive degrees start at first, corresponding to Koszul degree one.
   u is the difference of the two comparison maps. -/
inductive E {A : Type} (x : A) : A → Prop where
  | refl : E x x
inductive Has {A : Type} (P : A → Prop) : Prop where
  | intro : (a : A) → P a → Has P
inductive Level : Type where
  | first : Level
  | next : Level → Level
open Level
theorem trans {A : Type} {x y z : A} (h : E x y) (k : E y z) : E x z :=
  E.rec (motive := fun t _ => E x t) h k
theorem sym {A : Type} {x y : A} (h : E x y) : E y x :=
  E.rec (motive := fun t _ => E t x) E.refl h
theorem ap {A B : Type} (f : A → B) {x y : A} (e : E x y) : E (f x) (f y) :=
  E.rec (motive := fun t _ => E (f x) (f t)) E.refl e

variable {O : Type} {H : O → O → Type}
structure Category (H : O → O → Type)
    (o : {a b c : O} → H b c → H a b → H a c)
    (sub : {a b : O} → H a b → H a b → H a b) (z : {a b : O} → H a b) : Prop where
  assoc : {a b c d : O} → (x : H c d) → (y : H b c) → (v : H a b) →
    E (o (o x y) v) (o x (o y v))
  left : {a b c : O} → (x : H b c) → (y u : H a b) →
    E (o x (sub y u)) (sub (o x y) (o x u))
  right : {a b c : O} → (x y : H b c) → (u : H a b) →
    E (o (sub x y) u) (sub (o x u) (o y u))
  zeroL : {a b c : O} → (u : H a b) → E (o (@z b c) u) z
  zeroR : {a b c : O} → (u : H b c) → E (o u (@z a b)) z
  idR : {a b : O} → (u : H a b) → E (sub u z) u
  cancel : {a b : O} → (u : H a b) → E (sub u u) z
  separate : {a b : O} → (u v : H a b) → E (sub u v) z → E u v

structure Comparison (H : O → O → Type)
    (o : {a b c : O} → H b c → H a b → H a c) (z : {a b : O} → H a b)
    (S T : Level → O)
    (s : (i : Level) → H (S (next i)) (S i))
    (t : (i : Level) → H (T (next i)) (T i))
    (u : (i : Level) → H (S (next i)) (T (next i))) : Prop where
  source : (i : Level) → E (o (s i) (s (next i))) z
  firstZero : E (o (t first) (u first)) z
  chain : (i : Level) → E (o (t (next i)) (u (next i))) (o (u i) (s (next i)))
  lift : (i : Level) → (c : H (S (next i)) (T (next i))) → E (o (t i) c) z →
    Has (fun h : H (S (next i)) (T (next (next i))) => E (o (t (next i)) h) c)

variable {o : {a b c : O} → H b c → H a b → H a c}
    {sub : {a b : O} → H a b → H a b → H a b} {z : {a b : O} → H a b}
    {S T : Level → O}
    {s : (i : Level) → H (S (next i)) (S i)}
    {t : (i : Level) → H (T (next i)) (T i)}
    {u : (i : Level) → H (S (next i)) (T (next i))}
    (L : Category H (@o) (@sub) (@z)) (C : Comparison H (@o) (@z) S T s t u)
include L C
def Closed (i : Level) (h : H (S i) (T (next i))) :=
  E (o (t i) (sub (u i) (o h (s i)))) z
theorem seed : Closed (o := @o) (sub := @sub) (z := @z) (s := s) (t := t) (u := u) first z :=
  let e := trans (ap (sub (u first)) (L.zeroL (c := T (next first)) (s first))) (L.idR (u first))
  trans (ap (o (t first)) e) C.firstZero

theorem step (i : Level) (h : H (S i) (T (next i))) (e : Closed (o := @o) (sub := @sub) (z := @z) (s := s) (t := t) (u := u) i h) :
    Has (Closed (o := @o) (sub := @sub) (z := @z) (s := s) (t := t) (u := u) (next i)) :=
  let j := next i
  Has.rec (motive := fun _ => Has (Closed (o := @o) (sub := @sub) (z := @z) (s := s) (t := t) (u := u) j))
    (fun k hk =>
      let a := trans (L.assoc h (s i) (s j))
        (trans (ap (o h) (C.source i)) (L.zeroR (a := S (next j)) h))
      let b := trans (L.right (u i) (o h (s i)) (s j))
        (trans (ap (sub (o (u i) (s j))) a) (L.idR (o (u i) (s j))))
      let c := trans (sym (L.assoc (t j) k (s j)))
        (trans (ap (fun x => o x (s j)) hk) b)
      Has.intro k (trans (L.left (t j) (u j) (o k (s j)))
        (trans (ap (fun x => sub x (o (t j) (o k (s j)))) (C.chain i))
        (trans (ap (sub (o (u i) (s j))) c) (L.cancel (o (u i) (s j)))))))
    (C.lift i _ e)

theorem compare (n : Level) : Has (Closed (o := @o) (sub := @sub) (z := @z) (s := s) (t := t) (u := u) n) :=
  Level.rec (motive := fun i => Has (Closed (o := @o) (sub := @sub) (z := @z) (s := s) (t := t) (u := u) i))
    (Has.intro z (seed L C))
    (fun i ih => Has.rec (motive := fun _ => Has (Closed (o := @o) (sub := @sub) (z := @z) (s := s) (t := t) (u := u) (next i)))
      (fun h e => step L C i h e) ih) n

theorem top (n : Level) (injective : (c : H (S (next n)) (T (next n))) → E (o (t n) c) z → E c z) :
    Has (fun h : H (S n) (T (next n)) => E (u n) (o h (s n))) :=
  Has.rec (motive := fun _ => Has (fun h : H (S n) (T (next n)) => E (u n) (o h (s n))))
    (fun h e => Has.intro h (L.separate _ _ (injective _ e))) (compare L C n)

def sixth := next (next (next (next (next first))))
theorem six (injective : (c : H (S (next sixth)) (T (next sixth))) → E (o (t sixth) c) z → E c z)
    (ideal : H (S (next sixth)) (T (next sixth)) → Prop)
    (combination : (h : H (S sixth) (T (next sixth))) → ideal (o h (s sixth))) :
    ideal (u sixth) :=
  Has.rec (motive := fun _ => ideal (u sixth))
    (fun h e => E.rec (motive := fun x _ => ideal x) (combination h) (sym e))
    (top L C sixth injective)

end DetComparison


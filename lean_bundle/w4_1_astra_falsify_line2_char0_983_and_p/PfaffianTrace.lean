prelude
noncomputable section

namespace PfaffianTrace
/- Work in the Jacobian quotient. The two blocks are ordinary matrices over
   that quotient. The proof derives the supertrace cancellation using only
   ordinary cyclic trace, including the signs from all six differentiations. -/

inductive Eqv {A : Type} (x : A) : A → Prop where
  | refl : Eqv x x

theorem chain {A : Type} {x y z : A} (h : Eqv x y) (k : Eqv y z) : Eqv x z :=
  Eqv.rec (motive := fun z _ => Eqv x z) h k

theorem reverse {A : Type} {x y : A} (h : Eqv x y) : Eqv y x :=
  Eqv.rec (motive := fun y _ => Eqv y x) Eqv.refl h

theorem map {A B : Type} (f : A → B) {x y : A} (h : Eqv x y) : Eqv (f x) (f y) :=
  Eqv.rec (motive := fun y _ => Eqv (f x) (f y)) Eqv.refl h

variable {A R : Type}
structure Laws (mul add : A → A → A) (neg : A → A) (scalar : R → A)
    (tr : A → R) (plus sub times : R → R → R) (zero : R) : Prop where
  assoc : (a b c : A) → Eqv (mul (mul a b) c) (mul a (mul b c))
  negLeft : (a b : A) → Eqv (mul (neg a) b) (neg (mul a b))
  negRight : (a b : A) → Eqv (mul a (neg b)) (neg (mul a b))
  twice : (a : A) → Eqv (neg (neg a)) a
  cyclic : (a b : A) → Eqv (tr (mul a b)) (tr (mul b a))
  linear : (a b c : A) → Eqv (tr (mul (add a b) c)) (plus (tr (mul a c)) (tr (mul b c)))
  scale : (s : R) → (a : A) → Eqv (tr (mul (scalar s) a)) (times s (tr a))
  comm : (a b : R) → Eqv (plus a b) (plus b a)
  distrib : (s a b : R) → Eqv (times s (sub a b)) (sub (times s a) (times s b))
  cancel : (a : R) → Eqv (sub a a) zero

variable {mul add : A → A → A} {neg : A → A} {scalar : R → A}
         {tr : A → R} {plus sub times : R → R → R} {zero : R}
         (L : Laws mul add neg scalar tr plus sub times zero)
def Cross (mul : A → A → A) (neg : A → A) (p q a b : A) : Prop := Eqv (mul p a) (neg (mul b q))
def Pass (mul : A → A → A) (p q a b : A) : Prop := Eqv (mul p a) (mul b q)

include L
theorem two {p q r a b c d : A} (h : Cross mul neg p q a b) (k : Cross mul neg q r c d) :
    Pass mul p r (mul a c) (mul b d) :=
  chain (reverse (L.assoc p a c))
  (chain (map (fun x => mul x c) h)
  (chain (L.negLeft (mul b q) c)
  (chain (map neg (L.assoc b q c))
  (chain (map (fun x => neg (mul b x)) k)
  (chain (map neg (L.negRight b (mul d r)))
  (chain (L.twice (mul b (mul d r))) (reverse (L.assoc b d r))))))))

theorem append {p q r a b c d : A} (h : Pass mul p q a b) (k : Pass mul q r c d) :
    Pass mul p r (mul a c) (mul b d) :=
  chain (reverse (L.assoc p a c))
  (chain (map (fun x => mul x c) h)
  (chain (L.assoc b q c)
  (chain (map (mul b) k) (reverse (L.assoc b d r)))))

def word (mul : A → A → A) (a b c d e f : A) : A :=
  mul (mul a b) (mul (mul c d) (mul e f))

theorem six {p q a b c d e f u v w x y z : A}
    (h1 : Cross mul neg p q a u) (h2 : Cross mul neg q p b v) (h3 : Cross mul neg p q c w)
    (h4 : Cross mul neg q p d x) (h5 : Cross mul neg p q e y) (h6 : Cross mul neg q p f z) :
    Pass mul p p (word mul a b c d e f) (word mul u v w x y z) :=
  append L (two L h1 h2) (append L (two L h3 h4) (two L h5 h6))

theorem turn {p a b : A} (h : Pass mul p p a b) (w : A) :
    Eqv (tr (mul (mul p w) b)) (tr (mul (mul w p) a)) :=
  chain (map tr (L.assoc p w b))
  (chain (L.cyclic p (mul w b))
  (chain (map tr (L.assoc w b p))
  (chain (map (fun x => tr (mul w x)) (reverse h))
         (map tr (reverse (L.assoc w p a))))))

theorem split {p q c d : A} {s : R} (T : A)
    (h : Eqv (add (mul p d) (mul c q)) (scalar s)) :
    Eqv (times s (tr T))
      (plus (tr (mul (mul p d) T)) (tr (mul (mul c q) T))) :=
  chain (reverse (L.scale s T))
  (chain (map (fun x => tr (mul x T)) (reverse h)) (L.linear (mul p d) (mul c q) T))

theorem annihilation {p q c d A0 A1 : A} {s : R}
    (h : Pass mul p p A1 A0) (k : Pass mul q q A0 A1)
    (h0 : Eqv (add (mul p d) (mul c q)) (scalar s))
    (h1 : Eqv (add (mul q c) (mul d p)) (scalar s)) :
    Eqv (times s (sub (tr A0) (tr A1))) zero :=
  let e : Eqv (times s (tr A0)) (times s (tr A1)) :=
    chain (split L A0 h0)
    (chain (map (fun x => plus x (tr (mul (mul c q) A0))) (turn L h d))
    (chain (map (plus (tr (mul (mul d p) A1))) (reverse (turn L k c)))
    (chain (L.comm _ _) (reverse (split L A1 h1)))))
  chain (L.distrib s (tr A0) (tr A1))
  (chain (map (fun x => sub x (times s (tr A1))) e) (L.cancel _))

def Odd (A : Type) := (A → A → A) → A
def Odd.up (z : Odd A) : A := z (fun x _ => x)
def Odd.down (z : Odd A) : A := z (fun _ y => y)
structure Derivative (mul : A → A → A) (neg : A → A) (p q : A) (z : Odd A) : Prop where
  top : Cross mul neg p q z.down z.up
  bot : Cross mul neg q p z.up z.down

def KL (mul : A → A → A) (tr : A → R) (sub : R → R → R) (a b c d e f : Odd A) :=
  sub (tr (word mul a.up b.down c.up d.down e.up f.down))
        (tr (word mul a.down b.up c.down d.up e.down f.up))

/- p = M, q = its Pfaffian adjugate. The six derivative hypotheses come
   from the x-variables, the two variation identities from a free skew entry.
   s is that entry's signed complementary Pfaffian. -/
theorem entry_kills_KL {p q u v : A} {s : R} {a b c d e f : Odd A}
    (ha : Derivative mul neg p q a) (hb : Derivative mul neg p q b) (hc : Derivative mul neg p q c)
    (hd : Derivative mul neg p q d) (he : Derivative mul neg p q e) (hf : Derivative mul neg p q f)
    (ev : Eqv (add (mul p v) (mul u q)) (scalar s))
    (od : Eqv (add (mul q u) (mul v p)) (scalar s)) :
    Eqv (times s (KL mul tr sub a b c d e f)) zero :=
  annihilation L (six L ha.top hb.bot hc.top hd.bot he.top hf.bot)
    (six L ha.bot hb.top hc.bot hd.top he.bot hf.top) ev od


/- Differentiation can be performed upstairs, before substitution.
   B is the algebra of universal polynomial matrices. bar specializes
   those matrices and reduces modulo the six partial derivatives. -/
variable {B I : Type} {prodB : B → B → B} {bar : B → A} {M N F : B}

def Leibniz (prodB : B → B → B) (bar : B → A) (mul add : A → A → A) (d : B → A) :=
  (x y : B) → Eqv (d (prodB x y)) (add (mul (bar x) (d y)) (mul (d x) (bar y)))

omit L in
theorem differentiate {d : B → A} {target : A} (law : Leibniz prodB bar mul add d)
    (factor : Eqv (prodB M N) F) (value : Eqv (d F) target) :
    Eqv (add (mul (bar M) (d N)) (mul (d M) (bar N))) target :=
  chain (reverse (law M N)) (chain (map d factor) value)

def blocks (M N : B) (d : B → A) : Odd A := fun f => f (d M) (d N)

omit L in
theorem coordinate {d : B → A}
    (extract : (x y : A) → Eqv (add x y) (scalar zero) → Eqv x (neg y))
    (mn : Eqv (prodB M N) F) (nm : Eqv (prodB N M) F)
    (law : Leibniz prodB bar mul add d) (jac : Eqv (d F) (scalar zero)) :
    Derivative mul neg (bar M) (bar N) (blocks M N d) :=
  Derivative.mk (extract _ _ (differentiate law mn jac))
                (extract _ _ (differentiate law nm jac))

theorem pfaffian_annihilation
    (mn : Eqv (prodB M N) F) (nm : Eqv (prodB N M) F)
    (extract : (x y : A) → Eqv (add x y) (scalar zero) → Eqv x (neg y))
    (d : I → B → A) (laws : (i : I) → Leibniz prodB bar mul add (d i))
    (jac : (i : I) → Eqv (d i F) (scalar zero))
    (variation : B → A) (free : Leibniz prodB bar mul add variation)
    (pf4 : R) (cofactor : Eqv (variation F) (scalar pf4)) (a b c e f g : I) :
    Eqv (times pf4 (KL mul tr sub (blocks M N (d a)) (blocks M N (d b)) (blocks M N (d c))
      (blocks M N (d e)) (blocks M N (d f)) (blocks M N (d g)))) zero :=
  let h := fun i => coordinate extract mn nm (laws i) (jac i)
  entry_kills_KL L (h a) (h b) (h c) (h e) (h f) (h g)
    (differentiate free mn cofactor) (differentiate free nm cofactor)

#print axioms pfaffian_annihilation
end PfaffianTrace

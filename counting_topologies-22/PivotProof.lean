import Std
set_option autoImplicit false

/-! A deletion lemma for counting strict partial orders between two masks.
The pivot is none and the remaining vertices are some x. No native evaluation
or input files are used. This file proves the split rule, not a numerical run.
-/
namespace T22.Pivot

abbrev Edges (V : Type) := V → V → Prop

structure Fits {V : Type} (may must r : Edges V) : Prop where
  irrefl : ∀ x, ¬ r x x
  trans : ∀ {x y z}, r x y → r y z → r x z
  allowed : ∀ {x y}, r x y → may x y
  forced : ∀ {x y}, must x y → r x y

variable {V : Type}

structure Parts (V : Type) where
  down : V → Prop
  up : V → Prop
  core : Edges V

def split (r : Edges (Option V)) : Parts V :=
  ⟨fun a => r (some a) none, fun a => r none (some a),
   fun a b => r (some a) (some b)⟩

def join (p : Parts V) : Edges (Option V)
  | none, none => False
  | none, some b => p.up b
  | some a, none => p.down a
  | some a, some b => p.core a b

variable (may must : Edges (Option V))

/-- Predecessors form a lower set, successors an upper set. -/
def smallerMay (d u : V → Prop) : Edges V :=
  fun a b => may (some a) (some b) ∧ (d b → d a) ∧ (u a → u b)

/-- Every path through the deleted vertex forces an edge in the smaller instance. -/
def smallerMust (d u : V → Prop) : Edges V :=
  fun a b => must (some a) (some b) ∨ (d a ∧ u b)

structure Admissible (p : Parts V) : Prop where
  noLoop : ¬ must none none
  apart : ∀ a, p.up a → p.down a → False
  downMay : ∀ a, p.down a → may (some a) none
  upMay : ∀ a, p.up a → may none (some a)
  downMust : ∀ a, must (some a) none → p.down a
  upMust : ∀ a, must none (some a) → p.up a
  smaller : Fits (smallerMay may p.down p.up) (smallerMust must p.down p.up) p.core

theorem decompose {r : Edges (Option V)} (h : Fits may must r) :
    Admissible may must (split r) := by
  refine ⟨fun x => h.irrefl none (h.forced x), ?_, ?_, ?_, ?_, ?_, ?_⟩
  · exact fun a u d => h.irrefl none (h.trans (y := some a) u d)
  · exact fun _ e => h.allowed e
  · exact fun _ e => h.allowed e
  · exact fun _ e => h.forced e
  · exact fun _ e => h.forced e
  · constructor
    · exact fun a => h.irrefl (some a)
    · exact fun e f => h.trans e f
    · intro a b e
      exact ⟨h.allowed e, fun d => h.trans e d, fun u => h.trans u e⟩
    · intro a b e
      cases e with
      | inl f => exact h.forced f
      | inr f => exact h.trans (y := none) f.1 f.2

theorem reassemble {p : Parts V} (h : Admissible may must p) :
    Fits may must (join p) := by
  constructor
  · intro x
    cases x with
    | none => exact id
    | some a => exact h.smaller.irrefl a
  · intro x y z e f
    cases x <;> cases y <;> cases z
    · exact False.elim e
    · exact False.elim e
    · exact h.apart _ e f
    · exact (h.smaller.allowed f).2.2 e
    · exact False.elim f
    · exact h.smaller.forced (Or.inr ⟨e, f⟩)
    · exact (h.smaller.allowed e).2.1 f
    · exact h.smaller.trans e f
  · intro x y e
    cases x <;> cases y
    · exact False.elim e
    · exact h.upMay _ e
    · exact h.downMay _ e
    · exact (h.smaller.allowed e).1
  · intro x y e
    cases x <;> cases y
    · exact h.noLoop e
    · exact h.upMust _ e
    · exact h.downMust _ e
    · exact h.smaller.forced (Or.inl e)

abbrev Orders := {r : Edges (Option V) // Fits may must r}
abbrev Branches := {p : Parts V // Admissible may must p}

def cut (r : Orders may must) : Branches may must :=
  ⟨split r.val, decompose may must r.property⟩

def glue (p : Branches may must) : Orders may must :=
  ⟨join p.val, reassemble may must p.property⟩

theorem cut_glue (p : Branches may must) : cut may must (glue may must p) = p := by
  apply Subtype.ext
  rfl

theorem glue_cut (r : Orders may must) : glue may must (cut may must r) = r := by
  apply Subtype.ext
  change join (split r.val) = r.val
  funext a b
  cases a <;> cases b
  · exact propext ⟨False.elim, r.property.irrefl none⟩
  all_goals rfl

/-- Finite cardinality expressed by an exact listing with no repetitions. -/
def HasCount (X : Type) (n : Nat) : Prop :=
  ∃ f : Fin n → X, (∀ i j, f i = f j → i = j) ∧ (∀ x, ∃ i, f i = x)

theorem transport {X Y : Type} {n : Nat} (f : X → Y) (g : Y → X)
    (left : ∀ x, g (f x) = x) (right : ∀ y, f (g y) = y)
    (h : HasCount X n) : HasCount Y n := by
  obtain ⟨list, inj, onto⟩ := h
  refine ⟨fun i => f (list i), ?_, ?_⟩
  · intro i j e
    exact inj i j ((left _).symm.trans ((congrArg g e).trans (left _)))
  · intro y
    obtain ⟨i, hi⟩ := onto (g y)
    exact ⟨i, (congrArg f hi).trans (right y)⟩

theorem deletion_count (n : Nat) :
    HasCount (Orders may must) n ↔ HasCount (Branches may must) n :=
  ⟨transport (cut may must) (glue may must) (glue_cut may must) (cut_glue may must),
   transport (glue may must) (cut may must) (cut_glue may must) (glue_cut may must)⟩

/-- Group 0 is central. Groups 1,...,6 occur in cyclic order. Odd group
numbers correspond to the even wheel positions z0, z2, z4. -/
def wheelMask (group : Option V → Fin 7) : Edges (Option V) := fun x y =>
  let a := (group x).val
  let b := (group y).val
  x ≠ y ∧ (a = b ∨ a = 0 ∨
    (a % 2 = 1 ∧ b ≠ 0 ∧ (a+1 = b ∨ b+1 = a ∨ (a = 1 ∧ b = 6))))

/-- A wheel with an arbitrary labelled pivot. No edge is initially required.
The right side counts admissible disjoint choices and their smaller solutions. -/
theorem wheel_deletion (group : Option V → Fin 7) (n : Nat) :
    HasCount (Orders (wheelMask group) (fun _ _ => False)) n ↔
    HasCount (Branches (wheelMask group) (fun _ _ => False)) n :=
  deletion_count _ _ _

#print axioms deletion_count
#print axioms wheel_deletion

end T22.Pivot

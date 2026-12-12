module

public import Mathlib

public section

/-! 有限标号点集上的二元关系，同时也表示两侧各有 n 个点的二分图。 -/

namespace TN

abbrev Rel (n : Nat) := Fin n → Fin n → Prop

def IsPre {n : Nat} (R : Rel n) : Prop :=
  (∀ i, R i i) ∧ (∀ i j k, R i j → R j k → R i k)

abbrev Pre (n : Nat) := { R : Rel n // IsPre R }

end TN

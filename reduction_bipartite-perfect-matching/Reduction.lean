import Topology
import Matching

/-! 将所有标号拓扑的计数归约到一族二分图的完美匹配计数。 -/

namespace TN
noncomputable section
open scoped Classical

/-- 在固定点集 Fin n 上的全部拓扑数。 -/
def T (n : ℕ) : ℕ := Nat.card (Top n)

/-- 所有图上标记一个合格完美匹配的总数。 -/
theorem count_marked (n : ℕ) :
    (∑ R : Rel n, Nat.card (PM R)) = n.factorial * T n := by
  calc
    _ = Nat.card (Σ R : Rel n, PM R) := Nat.card_sigma.symm
    _ = Nat.card (Equiv.Perm (Fin n) × Pre n) := Nat.card_congr (markedEquiv n)
    _ = Nat.card (Equiv.Perm (Fin n)) * Nat.card (Pre n) := Nat.card_prod _ _
    _ = n.factorial * T n := by
      rw [← Nat.card_congr (topEquivPre n), Nat.card_eq_fintype_card (α := Equiv.Perm (Fin n)),
          Fintype.card_perm, Fintype.card_fin]
      rfl

/-- Mathlib 的 permanent 对列取乘积，故以左侧点 i 为列、右侧点 j 为行。 -/
def goodMatrix {n : ℕ} (R : Rel n) : Matrix (Fin n) (Fin n) ℕ :=
  fun j i => if good R i j then 1 else 0

/-- 过滤后的 0-1 矩阵的永久积恰好数出合格的完美匹配。 -/
theorem permanent_eq_card {n : ℕ} (R : Rel n) :
    (goodMatrix R).permanent = Nat.card (PM R) := by
  unfold Matrix.permanent goodMatrix PM
  rw [Nat.card_eq_fintype_card, Fintype.card_subtype]
  simp only [Finset.prod_boole, Finset.mem_univ, forall_true_left]
  rw [Finset.sum_boole, Nat.cast_id]

/-- 无除法形式，同时给出整除性。 -/
theorem permanent_sum (n : ℕ) :
    (∑ R : Rel n, (goodMatrix R).permanent) = n.factorial * T n := by
  simp_rw [permanent_eq_card]
  exact count_marked n

/-- 对所有自然数 n 成立，包含空集。 -/
theorem topology_count (n : ℕ) :
    T n = (∑ R : Rel n, (goodMatrix R).permanent) / n.factorial := by
  rw [permanent_sum, Nat.mul_div_cancel_left _ (Nat.factorial_pos n)]

end
end TN

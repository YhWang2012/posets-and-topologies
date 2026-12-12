import Basic

namespace TN

-- 匹配边的两个邻域之间必须包含所有交叉边。
def good {n : ℕ} (R : Rel n) (i j : Fin n) : Prop :=
  R i j ∧ ∀ a b, R a j → R i b → R a b

-- 左侧标号固定，用置换记录右侧的匹配端点。
abbrev PM {n : ℕ} (R : Rel n) :=
  {σ : Equiv.Perm (Fin n) // ∀ i, good R i (σ i)}

private theorem sameMarked {n : ℕ} (u v : Σ T : Rel n, PM T)
    (e : u.1 = v.1) (p : u.2.1 = v.2.1) : u = v := by
  rcases u with ⟨R, ⟨σ, h⟩⟩
  rcases v with ⟨S, ⟨τ, g⟩⟩
  change R = S at e
  change σ = τ at p
  cases e
  cases p
  rfl

-- 按匹配重排列，使每条匹配边落在主对角线上。
def markedEquiv (n : ℕ) :
    (Σ R : Rel n, PM R) ≃ (Equiv.Perm (Fin n) × Pre n) where
  toFun
    | ⟨R, ⟨σ, h⟩⟩ =>
      ⟨σ, ⟨fun i j => R i (σ j),
        fun i => (h i).1,
        fun i j k hij hjk => (h j).2 i (σ k) hij hjk⟩⟩
  invFun
    | ⟨σ, ⟨P, h⟩⟩ =>
      ⟨fun i j => P i (σ.symm j), ⟨σ, by
        intro i
        constructor
        · simpa only [Equiv.symm_apply_apply] using h.1 i
        · intro a b hai hib
          refine h.2 a i (σ.symm b) ?_ hib
          simpa only [Equiv.symm_apply_apply] using hai⟩⟩
  left_inv := by
    rintro ⟨R, ⟨σ, h⟩⟩
    refine sameMarked _ _ ?_ rfl
    change (fun i j => R i (σ (σ.symm j))) = R
    funext i j
    rw [Equiv.apply_symm_apply]
  right_inv := by
    rintro ⟨σ, ⟨P, h⟩⟩
    refine Prod.ext rfl (Subtype.ext ?_)
    change (fun i j => P i (σ.symm (σ j))) = P
    funext i j
    rw [Equiv.symm_apply_apply]

end TN

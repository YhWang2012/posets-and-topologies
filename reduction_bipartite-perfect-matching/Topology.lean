import Basic

namespace TN

abbrev Top (n : ℕ) := TopologicalSpace (Fin n)

-- 每个包含 j 的开集都包含 i 时，规定 i ≤ j。
def downRel {n : ℕ} (t : Top n) (i j : Fin n) : Prop :=
  ∀ U : Set (Fin n), @IsOpen _ t U → j ∈ U → i ∈ U

def toPre {n : ℕ} (t : Top n) : Pre n :=
  ⟨downRel t, by
    constructor
    · intro i U _ hi
      exact hi
    · intro i j k hij hjk U ho hk
      exact hij U ho (hjk U ho hk)⟩

-- 反向构造取预序的全部下集。
def lowerFor {n : ℕ} (R : Rel n) (U : Set (Fin n)) : Prop :=
  ∀ i j, R i j → j ∈ U → i ∈ U

@[instance_reducible] def toTop {n : ℕ} (r : Pre n) : Top n where
  IsOpen := lowerFor r.val
  isOpen_univ := by
    intro _ _ _ _
    exact Set.mem_univ _
  isOpen_inter := by
    intro U V hu hv i j hij h
    exact ⟨hu i j hij h.1, hv i j hij h.2⟩
  isOpen_sUnion := by
    intro F hf i j hij h
    obtain ⟨U, hu, hj⟩ := Set.mem_sUnion.mp h
    exact Set.mem_sUnion.mpr ⟨U, hu, hf U hu i j hij hj⟩

-- 用 j 的主下集检测任意一对点的预序关系。
theorem toPre_toTop {n : ℕ} (r : Pre n) : toPre (toTop r) = r := by
  apply Subtype.ext
  funext i j
  apply propext
  change (∀ U : Set (Fin n), lowerFor r.val U → j ∈ U → i ∈ U) ↔ r.val i j
  constructor
  · intro h
    exact h {k | r.val k j}
      (fun a b hab hbj => r.property.2 a b j hab hbj) (r.property.1 j)
  · intro hij U hu hj
    exact hu i j hij hj

-- 有限空间中，每个点的所有开邻域之交仍是开集。
theorem toTop_toPre {n : ℕ} (t : Top n) : toTop (toPre t) = t := by
  let _ : TopologicalSpace (Fin n) := t
  apply TopologicalSpace.ext
  funext U
  apply propext
  change lowerFor (downRel t) U ↔ IsOpen U
  constructor
  · intro low
    let N (j : Fin n) := ⋂ V : {V : Set (Fin n) // IsOpen V ∧ j ∈ V}, V.val
    have op (j : Fin n) : IsOpen (N j) := by
      unfold N
      exact isOpen_iInter_of_finite (fun V => V.property.1)
    have eq : U = ⋃ j : U, N j.val := by
      ext i
      constructor
      · intro hi
        exact Set.mem_iUnion.mpr ⟨⟨i, hi⟩, Set.mem_iInter.mpr (fun V => V.property.2)⟩
      · intro hi
        obtain ⟨j, hj⟩ := Set.mem_iUnion.mp hi
        apply low i j.val _ j.property
        intro V hv hjv
        exact Set.mem_iInter.mp hj ⟨V, hv, hjv⟩
    have hopen : IsOpen (⋃ j : U, N j.val) := isOpen_iUnion (fun j : U => op j.val)
    rw [← eq] at hopen
    exact hopen
  · intro ho i j hij hj
    exact hij U ho hj

def topEquivPre (n : ℕ) : Top n ≃ Pre n where
  toFun := toPre
  invFun := toTop
  left_inv := toTop_toPre
  right_inv := toPre_toTop

end TN

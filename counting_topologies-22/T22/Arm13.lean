import T22.Common
set_option autoImplicit false

/-! Nine marked extension counts on thirteen labels. -/
namespace T22.Arm13

def verify (W D : Std.HashMap Nat Nat) (m : Nat) : IO Unit := do
  let rs ← readBatch "arm13" m
  let n := (#[0,0,0,0,0,0,0,0,16999,183231,2567284,48659250,1226063686] : Array Nat)[m]!
  let sc := 27720^(m-10)
  demand (rs.size == 10 && rs[0]! == #[m,sc,n,sc*(← value W (canonical m #[0,0,0,0,0,0])),sc*(← value W (canonical m #[3,0,0,0,0,0]))]) "input mass"
  let table := if m == 12 then D else W
  let mut h := 0
  let rows : Array (Array Nat) := #[#[0,3,2,3,2,0],#[0,3,3,3,2,0],#[0,3,2,2,2,1],
    #[2,3,2,2,0,1],#[2,3,3,2,0,1],#[3,3,1,2,0,1],#[4,3,0,2,0,1],#[0,2,0,2,4,2],#[0,2,1,2,3,2]]
  for z in rows do
    let p := z[0]! + z[4]!
    let b := z[2]!
    let c := m+1-p-b
    let v ← value table (canonical c z)
    let unit := if p == 2 then 1 else 12
    for d in [:p] do
      demand ((p*unit) % (1+d) == 0) "marked maximum"
    let den := factorial c * factorial (p-1) * factorial b
    let t := rs[h+1]!
    demand (v > 0 && t.size == 2 && t[0]! == h && t[1]! * den == v * sc * unit * factorial m) "label sum"
    h := h+1
  demand (h == 9 && (m < 12 || D.size == h)) "coverage"
  IO.println s!"PASS arm13 m={m} rows={h}"

def run (w : Std.HashMap Nat Nat) : IO Unit := do
  let results ← readTable "data/direct/arm13.tsv"
  for m in [8, 9, 10, 11, 12] do verify w results m

end T22.Arm13

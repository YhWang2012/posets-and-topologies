import T22.Common
set_option autoImplicit false

/-! Twenty fixed-label counts with four neighbours in the designated block. -/
namespace T22.FourCap

def verify (W D : Std.HashMap Nat Nat) (m : Nat) : IO Unit := do
  let rs ← readBatch "fourcap" m
  let n := (#[0,0,0,0,0,0,0,0,16999,183231,2567284,48659250,1226063686] : Array Nat)[m]!
  let sc := 27720^(m-10)
  demand (rs.size == 23 && rs[0]! == #[m,sc,n,sc*(← value W (canonical m #[0,0,0,0,0,0])),sc*(← value W (canonical m #[3,0,0,0,0,0]))]) "input mass"
  demand (rs[21]! == #[20,sc*(← value W (canonical m #[4,0,0,0,0,0]))]) "core extension"
  demand (rs[22]! == #[21,sc*(360360/(m+1))*(← value W (canonical (m+1) #[4,0,0,0,0,0]))]) "larger extension"
  let table := if m == 12 then D else W
  let mut h := 0
  let rows : List (Nat × Nat × Nat × Nat) := [(0,4,2,0),(0,5,2,0),(0,6,2,0),
    (1,3,2,0),(1,4,2,0),(1,5,2,0),(1,6,2,0),(1,7,2,0),
    (2,2,2,0),(2,3,2,0),(2,4,2,0),(3,1,2,0),(3,2,2,0),
    (4,0,1,1),(5,0,1,1),(6,0,1,1),(1,3,1,1),(1,4,1,1),(2,2,1,1),(2,3,1,1)]
  for (a,b,j,k) in rows do
    let p := if a == 0 then b else a
    let r := if a == 0 then 0 else b
    let c := m+1-p-r
    let v ← value table (canonical c #[a,4,b,j,0,k])
    let unit := if p ≤ 2 then 1 else if p == 3 then 2 else 420
    for d in [:p] do
      demand ((p*unit) % (1+d) == 0) "marked maximum"
    let den := factorial c * factorial (p-1) * factorial r
    let t := rs[h+1]!
    demand (v > 0 && t.size == 2 && t[0]! == h && t[1]! * den == v * sc * unit * factorial m) "label sum"
    h := h+1
  demand (h == 20 && (m < 12 || D.size == h)) "coverage"
  IO.println s!"PASS fourcap m={m} rows={h} and two moments"

def run (w : Std.HashMap Nat Nat) : IO Unit := do
  let results ← readTable "data/direct/fourcap.tsv"
  for m in [8, 9, 10, 11, 12] do verify w results m

end T22.FourCap

import T22.Common
set_option autoImplicit false

/-! Core orders of size up to eleven with seven additional labels. -/
namespace T22.Core7

def verify (W D : Std.HashMap Nat Nat) (m : Nat) : IO Unit := do
  let rs ← readBatch "core7" m
  let n := (#[0,0,0,0,0,0,318,2045,16999,183231,2567284,46749427] : Array Nat)[m]!
  let sc := 1
  demand (rs.size == 440 && rs[0]! == #[m,sc,n,sc*(← value W (canonical m #[0,0,0,0,0,0])),sc*(← value W (canonical m #[7,0,0,0,0,0]))]) "input mass"
  let mut q := #[]
  for i in [:439] do
    let f := rs[i+1]!
    demand (f.size == 2 && f[0]! == i && f[1]! % sc == 0) "weight"
    q := q.push (f[1]! / sc)
  for t in [:6] do
    demand (q[t]! == (← value W (canonical m #[t,0,0,0,0,0]))) "extension"
  if m ≤ 9 then
    demand (q[6]! == (← value W (canonical m #[2,0,7,0,0,0]))) "product moment"
  let mut sum := 0
  let mut equations := 0
  for l in [:12] do
    for r in [:12] do
      let v := q[7+12*l+r]!
      sum := sum+v
      demand (v == q[7+12*r+l]! && ((v == 0) == decide (l+r ≥ m))) "reflection"
      if l > r || l+r ≥ m then continue
      let den := m * choose (m-1) l * choose (m-1-l) r
      let test ← marked W m l r 2 7
      demand (v == den*test) "marked point sum"
      equations := equations + 1
  demand (sum == m*q[6]!) "number of markings"
  let table := if m == 11 then D else W
  let mut seen : Std.HashSet Nat := {}
  for b in [:12] do
    for d in [:12] do
      for x in [:2] do
        let v := q[151+24*b+2*d+x]!
        if b+d > m then
          demand (v == 0) "empty"
          continue
        let k := canonical (m-b-d) #[b,7,d,1-x,x,0]
        let den := choose m b * choose (m-b) d
        demand (v > 0 && v == den * (← value table k)) "direct"
        seen := seen.insert k
  if m == 11 then
    demand (seen.size == D.size) "missing direct"
  IO.println s!"PASS core7 m={m} groups={seen.size} rows={equations}"


def run (w : Std.HashMap Nat Nat) : IO Unit := do
  let results ← readTable "data/direct/core7.tsv"
  for m in [7, 8, 9, 10, 11] do verify w results m

end T22.Core7

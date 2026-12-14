import T22.Common
set_option autoImplicit false

/-! Pair counts grouped by two distinguished maxima. -/
namespace T22.Corner13

def verify (W D : Std.HashMap Nat Nat) (m : Nat) : IO Unit := do
  let rs ← readBatch "corner13" m
  let n := (#[0,0,0,0,0,0,0,0,16999,183231,2567284,48659250,1226063686] : Array Nat)[m]!
  let sc := 27720^(m-10)
  demand (rs.size == 35 && rs[0]! == #[m,sc,n,sc*(← value W (canonical m #[0,0,0,0,0,0])),sc*(← value W (canonical m #[3,0,0,0,0,0]))]) "input mass"
  let s := sc*(360360/(m+1))
  demand (s*(m+1) == sc*360360) "scale"
  for i in [1:m+2] do demand (360360 % i == 0) "maximal symmetry"
  let table := if m == 12 then D else W
  demand (rs[1]! == #[0,s*(← value W (canonical (m+1) #[0,0,0,0,0,0]))]) "mass"
  demand (rs[2]! == #[1,s*(← value W (canonical (m+1) #[1,0,0,0,0,0]))]) "one"
  demand (rs[3]! == #[2,s*(← value W (canonical (m+1) #[3,0,0,0,0,0]))]) "three"
  demand (rs[4]! == #[3,s*(← value table (canonical (m+1) #[0,3,0,0,0,3]))]) "two triples"
  for j in [4:34] do
    let a := (j-4)/6
    let b := 2+(j-4)%6
    let x := if a == 4 then 2 else 3
    let y := if a == 1 || a == 3 then 2 else 3
    let d := if a ≤ 1 then 0 else 1
    let h := if a == 0 || a == 2 then 0 else 1
    let code := canonical (m+1-b-d) #[0,x,b,y,d,h]
    let v ← value table code
    let den := (if a ≤ 1 then s else sc)*choose (m+1-d) b
    demand (rs[1+j]! == #[j,v*den]) "marked pair"
  IO.println s!"PASS pair m={m} rows=34 scale={s}"

def run (w : Std.HashMap Nat Nat) : IO Unit := do
  let results ← readTable "data/direct/corner13.tsv"
  for m in [8, 9, 10, 11, 12] do verify w results m

end T22.Corner13

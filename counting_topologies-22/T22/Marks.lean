import T22.Direct
set_option autoImplicit false

/-! Verify each marked sum against its residues and the complete wheel table. -/
namespace T22.Marks

def run (w : Std.HashMap Nat Nat) : IO Unit := do
  let input ← IO.FS.readFile "data/residues/marks.in"
  let lines := (input.trimAscii.toString.splitOn "\n").toArray
  let ps ← parseLine lines[0]!
  let mut prod := 1
  for p in ps do
    demand (p > 1 && Nat.gcd prod p == 1) "noncoprime moduli"
    prod := prod*p
  let p20 : Nat := 2318349898859360533546006682188851320190219
  demand (ps == T22.Direct.moduli && prod > 12*p20) "CRT range too small"
  let cap8 := 9
  let cap11 := 6
  let cap12 := 5
  let maxCore := 12
  let mut seen : Std.HashSet (List Nat) := {}
  for i in [1:lines.size] do
    let row ← parseLine lines[i]!
    demand (row.size == 7+ps.size) "bad length"
    let m := row[0]!
    let l := row[1]!
    let r := row[2]!
    let d := row[3]!
    let u := row[4]!
    let den := row[5]!
    let a := row[6]!
    let key := [m,l,r,d,u]
    demand (!seen.contains key) "duplicate"
    seen := seen.insert key
    demand (6 ≤ m && m ≤ maxCore && l ≤ r && l+r < m && 2 ≤ d && d ≤ u && d+u+m ≤ 20) "domain"
    if d == 2 then
      demand ((m == 8 && u == 10) || (m == 10 && u == 8)) "bad pair"
    else
      demand (u ≤ #[11,10,cap8,8,7,cap11,cap12][m-6]!) "bad extension"
    demand (den * factorial l * factorial r * factorial (m-l-r-1) == factorial m) "multiplicity"
    demand ((← marked w m l r d u) == a) s!"marked sum at row {i}"
    let total := den*a
    demand (total > 0 && total ≤ m*p20) "out of range"
    for j in [:ps.size] do demand (total%ps[j]! == row[7+j]!) s!"CRT mismatch on line {i}"
  let upper := maxCore+1
  for m in [6:upper] do
    let cap := #[11,10,cap8,8,7,cap11,cap12][m-6]!
    for d in [3:cap+1] do
      for u in [d:cap+1] do
        if m+d+u > 20 then continue
        for l in [:m] do
          for r in [l:m-l] do demand (seen.contains [m,l,r,d,u]) "missing row"
  for m in [8,10] do
    for l in [:m] do
      for r in [l:m-l] do demand (seen.contains [m,l,r,2,18-m]) "missing two-point row"
  demand (seen.size == 1944) "row count"
  IO.println s!"PASS {seen.size} rows, {ps.size} residues per row, distinct keys, multiplicities, coprimality and CRT range verified."

end T22.Marks

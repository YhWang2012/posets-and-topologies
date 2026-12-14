import T22.Direct
set_option autoImplicit false

/-! Check the 319 profile cells against their marked sums. -/
namespace T22.Profiles

open T22.Direct (moduli limit19)

def p20 : Nat := 2318349898859360533546006682188851320190219

def batches : List (Nat × Nat × Nat × Nat × Nat) :=
  [(12,4,4,1,4),(12,3,5,1,3)]

def selected (d : Nat) : List (Nat × Nat) :=
  if d == 4 then [(0,0),(0,1),(0,2),(0,3),(1,1),(1,2),(2,2)]
  else [(0,0),(1,0),(1,1),(2,0),(2,1),(3,0)]

def batchName (m d u : Nat) : String := s!"prof{m}{d}{u}"

def run : IO Unit := do
  let mut modulus := 1
  for p in moduli do
    demand (p > 1 && Nat.gcd p modulus == 1 && Nat.gcd p 27720 == 1) "modulus error"
    modulus := modulus*p
  demand (modulus > 12*p20) "range error"
  let lines := ((← IO.FS.readFile "data/residues/marks.in").trimAscii.toString.splitOn "\n").toArray
  demand ((← parseLine lines[0]!) == moduli) "different primes"
  let mut prior : Std.HashMap (List Nat) Nat := {}
  for pos in [1:lines.size] do
    let v ← parseLine lines[pos]!
    demand (v.size == 12) "marked length"
    let t := v[5]!*v[6]!
    for h in [:5] do demand (t%moduli[h]! == v[h+7]!) "prior residue"
    prior := prior.insert [v[0]!,v[3]!,v[4]!,v[1]!,v[2]!] t
    prior := prior.insert [v[0]!,v[3]!,v[4]!,v[2]!,v[1]!] t
  let mut num := 0
  let mut checked := 0
  for (m,d,u,x,cap) in batches do
    let name := batchName m d u
    let keys := selected d
    for (l,r) in keys do
      demand (l+r ≤ cap && prior.contains [m,d,u,l,r]) "missing prior degree"
    demand (m+d+u == 20 && cap < m && x ≤ 1) "domain error"
    let width := if x == 0 then 1 else u+1
    let mut direct : Std.HashMap Nat Nat := {}
    if x == 1 then
      for line in (← IO.FS.readFile s!"data/direct/{name}.tsv").trimAscii.toString.splitOn "\n" do
        let v ← parseLine line
        demand (v.size == 8 && v[7]! ≤ limit19 && v[7]! > 0) "bad W"
        let mut k := 0
        let mut size := 0
        for h in [:7] do
          k := 32*k+v[h]!
          size := size+v[h]!
        demand (size == 19 && k == canonical v[0]! (v.extract 1 7) && !direct.contains k) "orbit error"
        direct := direct.insert k v[7]!
    let mut used : Std.HashSet Nat := {}
    let mut totals : Std.HashMap Nat Nat := {}
    let mut seen : Std.HashSet (List Nat) := {}
    let tbl ← IO.FS.readFile s!"data/residues/{name}-cells.in"
    for line in tbl.trimAscii.toString.splitOn "\n" do
      let v ← parseLine line
      demand (v.size == 16 && v.extract 0 5 == #[m,d,u,x,cap]) "batch mismatch"
      let l := v[5]!
      let r := v[6]!
      let i := v[7]!
      let j := v[8]!
      demand (keys.contains (l,r) && l+r ≤ cap && i ≤ d && j < width && !seen.contains [l,r,i,j]) "index error"
      seen := seen.insert [l,r,i,j]
      let c := m-1-l-r
      let mult := factorial m / (factorial l * factorial r * factorial c)
      demand (v[9]! == mult * choose d i * choose u j) "multiplicity error"
      let a := v[9]!*v[10]!
      demand (0 < a && a ≤ m*p20) "range error"
      for h in [:5] do demand (a%moduli[h]! == v[11+h]!) "residue error"
      let key := l*m+r
      totals := totals.insert key (totals.getD key 0+a)
      if x == 1 then
        let k := canonical c #[i,d-i,r,j,u-j,l]
        demand (direct.get? k == some v[10]!) "wrong orbit count"
        used := used.insert k
    demand (seen.size == keys.length*(d+1)*width && direct.size == used.size) "incomplete"
    for (l,r) in keys do
      let key := l*m+r
      demand (totals.contains key && totals.get? key == prior.get? [m,d,u,l,r]) "inconsistent marked count"
    num := num+1
    checked := checked+seen.size
    IO.println s!"PASS {name}, {seen.size} cells, {totals.size} marked totals, {direct.size} direct counts."
  demand (num == 2 && checked == 319) "unknown batch"
  IO.println s!"PASS selected profiles, {checked} cells, 5 residues per cell, multiplicities, direct orbits, marked sums."

end T22.Profiles

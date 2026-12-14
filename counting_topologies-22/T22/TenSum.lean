import T22.Common
set_option autoImplicit false

/-! Recover five omitted classes by four degree sums and one disjoint-upset sum. -/
namespace T22.TenSum

def checkT (W : Std.HashMap Nat Nat) (extra : Bool) (ref : Std.HashMap Nat Nat) : IO Unit := do
  let t := if extra then 9 else 8
  let D ← if extra then readTable "data/direct/ten19.tsv" else pure W
  let five ← readRows s!"data/aggregate/five10-{t}.txt"
  let ids := #[17419,95045,135294,136317,148904]
  demand (five.size == 5) "five unknowns"
  let mut pairs := #[1]
  for i in [:5] do
    let x := five[i]!
    demand (x.size == 2 && x[0]! == ids[i]! && x[1]! > 0) "missing count"
    pairs := pairs.push x[1]!
  let raw ← IO.FS.readFile s!"data/aggregate/tensum{t}.txt"
  let mut a := #[]
  for l in raw.trimAscii.toString.splitOn "\n" do
    let r ← parseLine (((l.replace " S " " 0 ").replace " D " " 1 ").replace " M " " 2 ")
    demand (r.size == 5) "row length"
    a := a.push r
  demand (a.size == 6*122) "groups"
  let mut mass := 0
  let mut count := 0
  for i in [:6] do
    let r := a[i*122]!
    demand (r[0]! == i && r[1]! == 0 && r[3]! > 0 && r[4]! > 0) "block header"
    if i > 0 then demand (r[4]! == r[3]! && (r[2]! == 1 || r[2]! == 2)) "pair weights"
    mass := mass+r[3]!
    count := count+r[2]!
    let mut h := i*122 + 1
    for mark in [1,2] do
      let cap := 12-mark
      let mut total := 0
      for b in [:cap] do
        for d in [:cap-b] do
          let row := a[h]!
          demand (row[0]! == i && row[1]! == mark && row[2]! == b && row[3]! == d) "key"
          if mark == 1 && b+d == 0 then demand (row[4]! == r[4]!) "block mass"
          total := total+row[4]!
          h := h+1
      if mark == 2 then demand (total == 10*r[4]!) "marked mass"
    demand (h == (i+1)*122) "coverage"
  demand (mass == (← value W (canonical 10 #[0,0,0,0,0,0])) && count == 2567284) "atlas"
  let mut seen : Std.HashSet Nat := {}
  let mut jj := 1
  let mut piv : Array (Array Int) := #[]
  for mark in [1,2] do
    let cap := 12-mark
    for b in [:cap] do
      for d in [:cap-b] do
        let mut x := 0
        let mut co := #[]
        for j in [:6] do
          let u := a[j*122+jj]![4]!
          x := x+pairs[j]!*u
          if j > 0 then co := co.push (Int.ofNat u)
        if mark == 1 then
          let k := canonical (10-b-d) #[b,t,d,0,0,0]
          let v ← value D k
          demand (v*choose 10 b*choose (10-b) d == x) "upset identity"
          if b == 3 && d == 4 then
            demand (v == (← value ref k)) "previously known value"
            piv := piv.push co
          seen := seen.insert k
        else
          let mut y := 0
          for i in [:t+1] do
            let k := canonical (9-b-d) #[d,t-i,i,b,0,0]
            y := y + choose t i * (← value W k)
          demand (x == 10 * choose 9 b * choose (9-b) d * y) "marked identity"
          if b == 0 && d ≤ 3 then piv := piv.push co
        jj := jj+1
  demand (seen.size == 36 && (!extra || D.size == 36)) "direct key count"
  demand (piv.size == 5) "pivots"
  -- The signed sum over permutations proves these rows independent.
  let mut det : Int := 0
  for w in [:3125] do
    let mut ok := true
    let mut z : Int := 1
    for j in [:5] do
      let y := (w / 5^j)%5
      z := z*piv[j]![y]!
      for i in [:j] do
        let x := (w / 5^i)%5
        if x == y then ok := false
        if x > y then z := -z
    if ok then det := det+z
  demand (det != 0) "independence of the five equations"
  IO.println s!"PASS ten plus {t}, 55 marked equations, 36 counts, 5 restored values, determinant {det}"


def run (w : Std.HashMap Nat Nat) : IO Unit := do
  checkT w false w
  checkT w true (← tableW "data/wheels/known.tsv")

end T22.TenSum

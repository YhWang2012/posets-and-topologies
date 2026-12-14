import T22.Common
set_option autoImplicit false

/-! Invert the two set-partition transforms by increasing total size. -/
namespace T22.Twins

def run : IO Unit := do
  let N := 22
  let f := (← IO.FS.readFile s!"data/layers/layer{N}.in").trimAscii.toString.splitOn "\n" |>.toArray
  let p ← parseLine f[1]!
  let header ← parseLine f[0]!
  demand (p.size == N+1 && header.size == 3 && header[0]! == N && header[2]! == p[N]!) "poset sizes"
  let mut levels : Array (Array Nat) := #[]
  for l in (← IO.FS.readFile "data/layers/earlier-minima.in").trimAscii.toString.splitOn "\n" do
    levels := levels.push (← parseLine l)
  demand (levels.size == 20) "small minimum rows"
  for h in [20:N+1] do
    let x := ((← IO.FS.readFile s!"data/layers/layer{h}.in").trimAscii.toString.splitOn "\n").toArray
    demand ((← parseLine x[1]!) == p.extract 0 (h+1)) "common prefix"
    levels := levels.push (← parseLine x[2]!)
  let mut s : Array (Array Nat) := #[#[1]]
  for n in [1:N+1] do
    let mut row := #[0]
    for j in [1:n+1] do
      row := row.push (s[n-1]![j-1]! + (if j < n then j*s[n-1]![j]! else 0))
    s := s.push row
  let mut D : Array Nat := #[]
  let mut R : Array (Array Nat) := #[]
  let mut checked := 0
  for n in [:N+1] do
    let l := levels[n]!
    demand (l.size == n+1 && l.foldl (· + ·) 0 == p[n]!) "sum of layers"
    let mut d := 0
    let mut row := #[]
    for k in [:n+1] do
      let m := n-k
      let c := choose n k
      demand (l[k]! % c == 0) "fixed minimum set"
      let fixed := l[k]! / c
      let mut below := 0
      for i in [:k+1] do
        for j in [:m+1] do
          if i+j < n then below := below + s[k]![i]! * s[m]![j]! * R[i+j]![i]!
      demand (below ≤ fixed) s!"twin reduction {n} {k}"
      let r := fixed - below
      demand (r % factorial k == 0) "faithfulness on non-minima"
      demand (r*r % (factorial k * factorial m) == 0) s!"orbit orders {n} {k}"
      if k > 2^m then demand (r == 0) "too many minimum points"
      if k == 2^m then demand (r == factorial k) "maximum distinct upsets"
      if k == 1 then demand (r == D[n-1]!) "unique least element"
      row := row.push r
      d := d + c*r
      checked := checked + 1
    R := R.push row
    D := D.push d
    let mut total := 0
    for k in [:n+1] do total := total + s[n]![k]! * D[k]!
    demand (total == p[n]! && d*d % factorial n == 0) s!"all twin-free orders {n}"
  let mut t := 0
  let mut lower := 0
  for i in [:N+1] do
    t := t + s[N]![i]! * p[i]!
    for j in [:i+1] do
      if j < N then lower := lower + s[N]![i]! * s[i]![j]! * D[j]!
  demand (t == header[1]! && lower + D[N]! == t) "double Stirling formula"
  let mut modulus := 1
  let mut z := factorial N
  for b in [2,3,5,7,11,13,17,19] do
    let mut v := 0
    for _ in [:N] do
      if z % b == 0 then
        z := z / b
        v := v+1
    modulus := modulus*b^((v+1)/2)
  demand (z == 1 && t%modulus == lower%modulus) "twin-free congruence"
  IO.println s!"PASS {checked} layers through {N}, D({N}) = {D[N]!}, T({N}) mod {modulus} = {lower%modulus}"

end T22.Twins

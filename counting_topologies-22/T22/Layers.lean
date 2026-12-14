import T22.Common
set_option autoImplicit false

/-! Recover minimum strata from dihedral orbits and check the Stirling transform via surjections. -/
namespace T22.Layers

def pair (n : Nat) : Nat := n*(n-1)/2
def tri (n : Nat) : Nat := n*(n-1)*(n-2)/6
def orb (z : Array Nat) : Array (Array Nat) := Id.run do
  let mut v := #[]
  for i in [:6] do
    for step in [1,5] do
      let mut w := #[z[0]!]
      for j in [:6] do w := w.push z[1+(i+step*j)%6]!
      if !(v.contains w) then v := v.push w
  return v

def code (k : Array Nat) (base : Nat) : Nat := k.foldl (fun x y => x*base+y) 0

def tripleScores : IO (Array (Nat × Nat × Nat × Int)) := do
  let mut ts := #[]
  for i in [:7] do
    for j in [i:7] do
      for l in [j:7] do
        let mut z := Array.replicate 7 0
        for q in [i,j,l] do z := z.set! q (z[q]! + 1)
        let c := (orb z).foldl (fun a x => min a (code x 10)) 9999999
        let v : Int ← match c with
          | 3 => pure 30
          | 12 => pure (-40)
          | 102 => pure 80
          | 111 => pure 135
          | 1002 => pure 30
          | 1011 => pure 35
          | 10101 => pure (-315)
          | 1000002 => pure 15
          | 1000011 => pure 35
          | 1000101 => pure 0
          | 1001001 => pure 15
          | 2000001 => pure 10
          | 3000000 => pure 15
          | _ => throw (IO.userError "triple shape")
        ts := ts.push (i,j,l,v)
  demand (ts.size == 84) "triple total"
  return ts

def stratum (N : Nat) : IO Unit := do
  let mut r := #[]
  for l in (← IO.FS.readFile s!"data/layers/layer{N}.in").trimAscii.toString.splitOn "\n" do
    r := r.push (← parseLine l)
  if N == 22 then
    demand (r.size == 27) "order-22 layer header"
    r := r ++ (← readRows "data/wheels/W22.tsv")
  let top := r[0]!
  let P := r[1]!
  let L := r[2]!
  let G := r[3]!
  demand (20 ≤ N && N ≤ 22 && top.size == 3 && top[0]! == N) "order"
  demand (P.size == N+1 && L.size == N+1 && G.size == N+1 && L[0]! == 0) "length"
  demand (P[N]! == top[2]! && P[0]! == 1) "posets"
  demand (r.size == N+5+(if N == 20 then 8925 else if N == 21 then 11845 else 15497)) "orbit counts"
  let n := N-1
  let ts ← tripleScores
  let mut A2 := 0
  let mut A3 := 0
  let mut A4 : Int := 0
  let mut A5 : Int := 0
  let mut tot := 0
  let mut last := 0
  let mut fact := #[]
  for i in [:N+1] do fact := fact.push (factorial i)
  for h in [N+5:r.size] do
    let row := r[h]!
    demand (row.size == 8 && row[7]! > 0 && row[7]! ≤ P[N-3]!) "wheel count"
    let k := row.extract 0 7
    demand (k.foldl (· + ·) 0 == N-3) "wheel size"
    let tag := code k 32
    demand (tag > last) "ordered disjoint representatives"
    last := tag
    let v := row[7]!
    let w := orb k
    tot := tot+w.size
    let mut den := 1
    for i in k do den := den*fact[i]!
    demand (fact[n]! % den == 0) "multinomial"
    let b := fact[n]! / den
    let mut quad : Int := 0
    let mut other := 0
    for z in w do
      demand (code z 32 ≥ tag) "canonical key"
      let c := z[0]!
      let a := z[1]!
      let d := z[4]!
      quad := quad + Int.ofNat (2*pair a + pair c) - Int.ofNat (a*c + 2*a*d)
      let top2 := b*(d+z[5]!)*tri (a+z[2]!)
      let denom := c + z[3]! + z[6]! + 1
      demand (top2 % denom == 0) "triple normalization"
      other := other + top2/denom
    let mut score : Int := 0
    for (i,j,l,x) in ts do
      let a := k[i]!
      let d := k[j]!
      let e := k[l]!
      let mult := if i == l then tri a else if i == j then pair a * e else if j == l then a * pair d else a*d*e
      score := score + x*Int.ofNat mult
    let scale := b*w.size*v
    A2 := A2+scale
    A3 := A3+k[0]!*scale
    A4 := A4+quad*Int.ofNat (b*v)
    A5 := A5+score*Int.ofNat scale+Int.ofNat (180*other*v)
  demand (tot == choose (N+3) 6) "all seven-part weak compositions"
  let mut special := 0
  for i in [:n] do special := special + choose (n-1) i * P[i]! * P[n-1-i]! * (n-1-i) * tri i
  A5 := A5 + 180*(Int.ofNat (n*special)-Int.ofNat (choose n 5*P[n]!))
  demand (L[1]! == N*P[n]! && L[2]! == pair N*P[n]!) "one and two minima"
  demand (6*L[3]! == N*A2 && 24*L[4]! == N*A3) "three and four minima"
  demand (Int.ofNat (60*L[5]!) == Int.ofNat N*A4) "five minima"
  demand (Int.ofNat (720*L[6]!) == Int.ofNat N*A5) "six minima"
  for k in [7:N+1] do
    let mut z : Int := 0
    for j in [:N-k+1] do
      let a := Int.ofNat (choose (N-k) j * r[4+N-k-j]![0]!)
      z := if j % 2 == 0 then z+a else z-a
    demand (Int.ofNat L[k]! == Int.ofNat (choose N k) * z) s!"inclusion exclusion {k}"
  let mut sum := 0
  for k in [:N+1] do
    let c := choose N k
    demand (L[k]! % c == 0 && (k == 0 || L[k]! > 0)) "fixed labelled minimum set"
    let mut marked := 0
    for j in [k:N+1] do marked := marked + choose j k*L[j]!
    demand (c*G[k]! == marked) "minimum moments"
    if N-k ≤ 15 then demand (G[k]! == r[4+N-k]![0]!) "given moment"
    sum := sum+L[k]!
  demand (sum == P[N]!) "all posets"
  let mut allT := 0
  for k in [1:N+1] do
    let mut z : Int := 0
    for j in [:k+1] do
      let a := Int.ofNat (choose k j*j^N)
      z := if (k-j)%2 == 0 then z+a else z-a
    demand (z > 0 && z.toNat % fact[k]! == 0) "surjections"
    allT := allT + (z.toNat / fact[k]!)*P[k]!
  demand (allT == top[1]!) "topologies by surjections"
  if N == 20 then demand (allT == 2444993644239788020763559347254270305422234) "T20"
  if N == 21 then demand (allT == 11642965089261732001208612355365207830684090459) "T21"
  IO.println s!"PASS order {N}, wheel representatives {r.size-N-5}, all {N} minimum layers, P = {sum}, T = {allT}"

end T22.Layers

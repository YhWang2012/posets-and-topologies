import Std
set_option autoImplicit false
/-! Exhaust the naturally labelled orders on four and five points.
The two computations below use native_decide. See Audit.lean for the trust boundary. -/
namespace T22.Flags

-- Vertex 0 is isolated. The remaining labels are in a linear extension.
def below (e i j : Nat) : Bool :=
  decide (0 < i ∧ i < j) && e.testBit ((j-1)*(j-2)/2 + (i-1))

def transitive (n e : Nat) : Bool := Id.run do
  for a in [1:n+1] do
    for b in [a+1:n+1] do
      if below e a b then
        for c in [b+1:n+1] do
          if below e b c && !(below e a c) then return false
  return true

def sign (e i j : Nat) : Int :=
  if below e i j then 1 else if below e j i then -1 else 0

def tri (e a i j : Nat) : Int :=
  sign e a i + sign e i j + sign e j a

-- 0 is the centre, 1..6 are in cyclic order.
def colour (u v : Int) : Nat :=
  if u == 0 && v == 0 then 0
  else if u == -1 && v == -1 then 1
  else if u == -1 && v == 0 then 2
  else if u == 0 && v == 1 then 3
  else if u == 1 && v == 1 then 4
  else if u == 1 && v == 0 then 5
  else if u == 0 && v == -1 then 6
  else 7

def quadWeight (c : Array Nat) : Int :=
  let a := Int.ofNat c[1]!
  let g := Int.ofNat c[4]!
  let b := Int.ofNat c[0]!
  a*(a-1)+g*(g-1)-(a+g)*b-4*a*g+b*(b-1)

def tripleWeight (c : Array Nat) : Int := Id.run do
  let mut adjacent := 0
  let mut distTwo := 0
  let mut same := 0
  for j in [:6] do
    let x := c[j+1]!
    same := same+x*(x-1)/2
    adjacent := adjacent+x*c[(j+1)%6+1]!
    distTwo := distTwo+x*c[(j+2)%6+1]!
  if c[0]! == 3 then return 15
  if c[0]! == 2 then return 10
  if c[0]! == 1 then
    if adjacent == 1 then return 35
    if distTwo == 1 then return 0
    return 15
  if same == 3 then return 30
  if same == 1 then
    if adjacent == 2 then return -40
    if distTwo == 2 then return 80
    return 30
  if adjacent == 2 then return 135
  if adjacent == 1 then return 35
  return -315

def one (n e : Nat) : Bool := Id.run do
  let mut score : Int := 0
  for a in [:n+1] do
    for x in [:n+1] do
      if x == a then continue
      for y in [:n+1] do
        if y == x || y == a then continue
        let h := tri e a x y
        if h == 0 then
          let mut c := Array.replicate 7 0
          for v in [:n+1] do
            if v == x || v == y || v == a then continue
            let j := colour (tri e a x v) (tri e a y v)
            if j > 6 then return false
            c := c.set! j (c[j]!+1)
          score := score + (if n == 4 then quadWeight c else tripleWeight c)
        if n == 5 && h == 1 then
          let mut first := 0
          let mut ok := true
          for v in [:n+1] do
            if v == x || v == y || v == a then continue
            let u := tri e a x v
            let w := tri e a y v
            let j := if u == -1 && w == -1 then 1 else if u == 1 && w == -1 then 2 else if u == 1 && w == 1 then 3 else 0
            if j == 0 || (first != 0 && j != first) then ok := false
            first := j
          if ok then score := score+60
  let expected := if n == 4 then (if e == 0 then 120 else 0) else (if e == 0 then 1800 else 1080)
  return score == expected

def exhaustive (n count : Nat) : Bool := Id.run do
  let mut valid := 0
  for e in [:2^(n*(n-1)/2)] do
    if transitive n e then
      if !(one n e) then return false
      valid := valid+1
  return valid == count

theorem fourPoint : exhaustive 4 40 = true := by native_decide
theorem fivePoint : exhaustive 5 357 = true := by native_decide

end T22.Flags

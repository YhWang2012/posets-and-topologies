import Std
set_option autoImplicit false

/-! Input validation and canonical dihedral representatives. Each coordinate
fits in five bits. Digit zero of a shape labels the central block. -/
namespace T22

def demand (b : Bool) (msg : String) : IO Unit := do
  if !b then throw (IO.userError msg)

def parseLine (s : String) : IO (Array Nat) := do
  let mut a := #[]
  for word in s.trimAscii.toString.splitOn " " do
    let some v := word.toNat? | throw (IO.userError "expected a natural number")
    a := a.push v
  return a

def factorial (n : Nat) : Nat := Id.run do
  let mut r := 1
  for i in [:n] do r := r*(i+1)
  return r

def canonical (c : Nat) (z : Array Nat) : Nat := Id.run do
  let mut best := 32^7
  for first in [:6] do
    for step in [1,5] do
      let mut code := c
      for j in [:6] do
        code := 32*code + z[(first+j*step)%6]!
      if code < best then best := code
  return best

def choose (n k : Nat) : Nat := if n < k then 0 else factorial n / (factorial k * factorial (n-k))

def tableW (file : String) : IO (Std.HashMap Nat Nat) := do
  let content ← IO.FS.readFile file
  let mut a : Std.HashMap Nat Nat := {}
  for line in content.trimAscii.toString.splitOn "\n" do
    if line.startsWith "G " then continue
    let r ← parseLine (line.replace "W " "")
    demand (r.size == 8 && r[7]! > 0) "invalid W"
    let mut k := 0
    for i in [:7] do
      demand (r[i]! ≤ 19) "order bound"
      k := k*32+r[i]!
    demand (k == canonical r[0]! (r.extract 1 7) && !a.contains k) "duplicate or noncanonical W"
    a := a.insert k r[7]!
  return a

def value (a : Std.HashMap Nat Nat) (k : Nat) : IO Nat := do
  let some v := a.get? k | throw (IO.userError s!"missing key {k}")
  return v

def readRows (p : String) : IO (Array (Array Nat)) := do
  let mut r := #[]
  for l in (← IO.FS.readFile p).trimAscii.toString.splitOn "\n" do
    r := r.push (← parseLine l)
  return r

def readTable (p : String) : IO (Std.HashMap Nat Nat) := do
  let mut a : Std.HashMap Nat Nat := {}
  for r in (← readRows p) do
    demand (r.size == 8 && r[7]! > 0) "invalid record"
    let k := canonical r[0]! (r.extract 1 7)
    demand (!a.contains k) "duplicate"
    a := a.insert k r[7]!
  return a

/-- Read one order from a file of tagged, blank-line separated blocks. -/
def readBatch (name : String) (m : Nat) : IO (Array (Array Nat)) := do
  let path := s!"data/aggregate/{name}.txt"
  let raw := (← IO.FS.readFile path).replace "\r\n" "\n"
  let mut rows := #[]
  for block in raw.trimAscii.toString.splitOn "\n\n" do
    let lines := (block.splitOn "\n").toArray
    if lines[0]! == s!"@{m}" then
      demand rows.isEmpty s!"repeated order {m} in {path}"
      for i in [1:lines.size] do rows := rows.push (← parseLine lines[i]!)
  demand (!rows.isEmpty) s!"missing order {m} in {path}"
  return rows

/-- Sum over both parts of a marked point. -/
def marked (w : Std.HashMap Nat Nat) (m l r d u : Nat) : IO Nat := do
  demand (m > l+r && m+d+u ≤ 20) "out-of-range marking"
  let mut total := 0
  for i in [:d+1] do
    for j in [:u+1] do
      let k := canonical (m-1-l-r) #[i,d-i,l,j,u-j,r]
      total := total + choose d i * choose u j * (← value w k)
  return total

end T22

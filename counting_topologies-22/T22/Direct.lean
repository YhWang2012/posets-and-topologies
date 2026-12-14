import T22.Common
set_option autoImplicit false

/-! Check the modular columns and labelling factors for all completed batches. -/
namespace T22.Direct

structure Batch where
  name : String
  m : Nat
  t : Nat
  seq : Bool
  labels : Array (Nat × Nat × Nat)

def two : Array (Nat × Nat × Nat) :=
  #[(2,0,0),(0,2,0),(1,0,1),(1,1,0),(1,0,0),(0,1,0),(0,0,0)]

def batches : List Batch := [
  ⟨"four",10,5,false,#[(2,2,0),(1,2,1)]⟩,
  ⟨"eleven3",11,5,true,#[(2,1,0),(1,1,1),(1,2,0),(0,3,0),(1,1,0),(2,0,1),(1,0,1),(3,0,0)]⟩,
  ⟨"ten7",10,7,true,two⟩,
  ⟨"reuse710",7,10,true,two⟩,
  ⟨"eleven4",11,4,false,#[(2,2,0),(1,2,1),(3,1,0),(2,1,1),(1,3,0)]⟩,
  ⟨"fiveextra",10,4,false,#[(3,2,0),(2,3,0),(2,2,1),(1,3,1)]⟩,
  ⟨"twelve4",12,4,true,#[(2,1,0),(1,1,1),(1,2,0),(0,3,0),(1,1,0),(2,0,1),(1,0,1),(3,0,0)]⟩,
  ⟨"nine8",9,8,true,two⟩,
  ⟨"eight9",8,9,true,two⟩,
  ⟨"twelve5",12,5,true,two⟩,
  ⟨"eight10",8,10,true,#[(1,0,0),(0,1,0),(0,0,0)]⟩,
  ⟨"ten8",10,8,true,#[(1,0,0),(0,1,0),(0,0,0)]⟩,
  ⟨"eleven6",11,6,true,two⟩ ]

def moduli : Array Nat := #[1000000007,1000000009,998244353,1004535809,469762049]
def limit19 : Nat := 646099441937791106493755218560442089979

def checkBatch (bch : Batch) : IO Unit := do
  let name := bch.name
  let m := bch.m
  let scale := if m == 12 then 27720^2 else if m == 11 then 27720 else 1
  let mut data : Std.HashMap Nat Nat := {}
  let lines ← IO.FS.readFile s!"data/direct/{name}.tsv"
  for line in lines.trimAscii.toString.splitOn "\n" do
    let val ← parseLine line
    demand (val.size == 8 && val[7]! > 0 && val[7]! ≤ limit19) "invalid count"
    let mut code := 0
    let mut sum := 0
    for j in [:7] do
      demand (val[j]! ≤ 19) "part too large"
      sum := sum + val[j]!
      code := code*32 + val[j]!
    demand (sum ≤ 19 && code == canonical val[0]! (val.extract 1 7)) "bad representative"
    demand (!data.contains code) "duplicate orbit"
    data := data.insert code val[7]!
  let residues ← parseLine (← IO.FS.readFile s!"data/residues/{name}-mods.in")
  let size := (m+1)*(m+1)
  let width := size*bch.labels.size
  demand (residues.size == moduli.size*width) "residue table size mismatch"
  let mut seen : Std.HashSet Nat := {}
  let mut tested := 0
  for i in [:bch.labels.size] do
    let (x,s,y) := bch.labels[i]!
    demand (m + bch.t + x + s + y ≤ 19) "total exceeds 19"
    for b in [:m+1] do
      for d in [:m+1] do
        let v := b*(m+1)+d
        let index := if bch.seq then v*bch.labels.size+i else i*size+v
        let mut num := 0
        if b+d ≤ m then
          let c := m-b-d
          let code := canonical c #[b,bch.t,d,x,s,y]
          let some w := data[code]? | throw (IO.userError s!"missing orbit in {name}")
          let den := factorial b * factorial d * factorial c
          let mult := factorial m / den
          demand (mult * den == factorial m && mult ≤ 3^m) "bad group multiplicity"
          num := w*mult
          seen := seen.insert code
          tested := tested+1
        for h in [:moduli.size] do
          let p := moduli[h]!
          demand (residues[h*width+index]! == (num*scale)%p) s!"bad residue {name} {b} {d} {i} {h}"
  demand (seen.size == data.size) "unexpected orbit"
  IO.println s!"PASS {name} totals {tested}, distinct orbits {seen.size}, residues {residues.size}"

def run : IO Unit := do
  let mut prod := 1
  for p in moduli do
    demand (p > 1 && Nat.gcd prod p == 1 && Nat.gcd p 27720 == 1) "moduli not usable"
    prod := prod*p
  demand (prod > 3^12*limit19) "insufficient range"
  let mut total := 0
  for b in batches do
    checkBatch b
    total := total + 1
  demand (total == 13) "bad batch arguments"
  IO.println "PASS CRT uniqueness, scaling, orbit coverage and all residues"

end T22.Direct

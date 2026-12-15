import T22.Result
set_option autoImplicit false

/-! # Fixed-input certificates for the 22-point computation

Put this file next to T22.lean and run lake env lean ./TableProof.lean after lake build.
The strings below are included at elaboration. Each checker is pure and fails closed.
The three theorems concern the supplied integers and their arithmetic relations.
They do not assert equality to counts of mathematically defined partial orders.
The final commands show the native evaluation dependencies of these proofs.
-/
namespace T22.Embedded

abbrev Check := Except String

def readFile (path : String) : Check String :=
  match path with
  | "data/aggregate/arm13.txt" => .ok (include_str "data/aggregate/arm13.txt")
  | "data/aggregate/core6.txt" => .ok (include_str "data/aggregate/core6.txt")
  | "data/aggregate/core7.txt" => .ok (include_str "data/aggregate/core7.txt")
  | "data/aggregate/corner13.txt" => .ok (include_str "data/aggregate/corner13.txt")
  | "data/aggregate/five10-8.txt" => .ok (include_str "data/aggregate/five10-8.txt")
  | "data/aggregate/five10-9.txt" => .ok (include_str "data/aggregate/five10-9.txt")
  | "data/aggregate/fourcap.txt" => .ok (include_str "data/aggregate/fourcap.txt")
  | "data/aggregate/tensum8.txt" => .ok (include_str "data/aggregate/tensum8.txt")
  | "data/aggregate/tensum9.txt" => .ok (include_str "data/aggregate/tensum9.txt")
  | "data/certificates/columns.tsv" => .ok (include_str "data/certificates/columns.tsv")
  | "data/certificates/matrix.in" => .ok (include_str "data/certificates/matrix.in")
  | "data/certificates/solution.in" => .ok (include_str "data/certificates/solution.in")
  | "data/certificates/target-plan.in" => .ok (include_str "data/certificates/target-plan.in")
  | "data/certificates/target-plan.tsv" => .ok (include_str "data/certificates/target-plan.tsv")
  | "data/direct/arm13.tsv" => .ok (include_str "data/direct/arm13.tsv")
  | "data/direct/core6.tsv" => .ok (include_str "data/direct/core6.tsv")
  | "data/direct/core7.tsv" => .ok (include_str "data/direct/core7.tsv")
  | "data/direct/corner13.tsv" => .ok (include_str "data/direct/corner13.tsv")
  | "data/direct/eight10.tsv" => .ok (include_str "data/direct/eight10.tsv")
  | "data/direct/eight9.tsv" => .ok (include_str "data/direct/eight9.tsv")
  | "data/direct/eleven3.tsv" => .ok (include_str "data/direct/eleven3.tsv")
  | "data/direct/eleven4.tsv" => .ok (include_str "data/direct/eleven4.tsv")
  | "data/direct/eleven6.tsv" => .ok (include_str "data/direct/eleven6.tsv")
  | "data/direct/fiveextra.tsv" => .ok (include_str "data/direct/fiveextra.tsv")
  | "data/direct/four.tsv" => .ok (include_str "data/direct/four.tsv")
  | "data/direct/fourcap.tsv" => .ok (include_str "data/direct/fourcap.tsv")
  | "data/direct/nine8.tsv" => .ok (include_str "data/direct/nine8.tsv")
  | "data/direct/prof1235.tsv" => .ok (include_str "data/direct/prof1235.tsv")
  | "data/direct/prof1244.tsv" => .ok (include_str "data/direct/prof1244.tsv")
  | "data/direct/reuse710.tsv" => .ok (include_str "data/direct/reuse710.tsv")
  | "data/direct/ten19.tsv" => .ok (include_str "data/direct/ten19.tsv")
  | "data/direct/ten7.tsv" => .ok (include_str "data/direct/ten7.tsv")
  | "data/direct/ten8.tsv" => .ok (include_str "data/direct/ten8.tsv")
  | "data/direct/twelve4.tsv" => .ok (include_str "data/direct/twelve4.tsv")
  | "data/direct/twelve5.tsv" => .ok (include_str "data/direct/twelve5.tsv")
  | "data/layers.tsv" => .ok (include_str "data/layers.tsv")
  | "data/layers/earlier-minima.in" => .ok (include_str "data/layers/earlier-minima.in")
  | "data/layers/layer20.in" => .ok (include_str "data/layers/layer20.in")
  | "data/layers/layer21.in" => .ok (include_str "data/layers/layer21.in")
  | "data/layers/layer22.in" => .ok (include_str "data/layers/layer22.in")
  | "data/residues/eight10-mods.in" => .ok (include_str "data/residues/eight10-mods.in")
  | "data/residues/eight9-mods.in" => .ok (include_str "data/residues/eight9-mods.in")
  | "data/residues/eleven3-mods.in" => .ok (include_str "data/residues/eleven3-mods.in")
  | "data/residues/eleven4-mods.in" => .ok (include_str "data/residues/eleven4-mods.in")
  | "data/residues/eleven6-mods.in" => .ok (include_str "data/residues/eleven6-mods.in")
  | "data/residues/fiveextra-mods.in" => .ok (include_str "data/residues/fiveextra-mods.in")
  | "data/residues/four-mods.in" => .ok (include_str "data/residues/four-mods.in")
  | "data/residues/marks.in" => .ok (include_str "data/residues/marks.in")
  | "data/residues/nine8-mods.in" => .ok (include_str "data/residues/nine8-mods.in")
  | "data/residues/prof1235-cells.in" => .ok (include_str "data/residues/prof1235-cells.in")
  | "data/residues/prof1244-cells.in" => .ok (include_str "data/residues/prof1244-cells.in")
  | "data/residues/reuse710-mods.in" => .ok (include_str "data/residues/reuse710-mods.in")
  | "data/residues/ten7-mods.in" => .ok (include_str "data/residues/ten7-mods.in")
  | "data/residues/ten8-mods.in" => .ok (include_str "data/residues/ten8-mods.in")
  | "data/residues/twelve4-mods.in" => .ok (include_str "data/residues/twelve4-mods.in")
  | "data/residues/twelve5-mods.in" => .ok (include_str "data/residues/twelve5-mods.in")
  | "data/wheels/known.tsv" => .ok (include_str "data/wheels/known.tsv")
  | "data/wheels/low.tsv" => .ok (include_str "data/wheels/low.tsv")
  | "data/wheels/W22.tsv" => .ok (include_str "data/wheels/W22.tsv")
  | _ => .error s!"missing embedded table {path}"

end T22.Embedded

/-! Input validation and canonical dihedral representatives. Each coordinate
fits in five bits. Digit zero of a shape labels the central block. -/
namespace T22.Embedded

def demand (b : Bool) (msg : String) : Check Unit := do
  if !b then throw (msg)

def parseLine (s : String) : Check (Array Nat) := do
  let mut a := #[]
  for word in s.trimAscii.toString.splitOn " " do
    let some v := word.toNat? | throw ("expected a natural number")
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

def tableW (file : String) : Check (Std.HashMap Nat Nat) := do
  let content ← readFile file
  let mut a : Std.HashMap Nat Nat := {}
  for line in content.trimAscii.toString.splitOn "\n" do
    let r ← parseLine line
    demand (r.size == 8 && r[7]! > 0) "invalid W"
    let order := (r.extract 0 7).foldl (· + ·) 0
    if file == "data/wheels/low.tsv" then demand (order < 19) "low shape"
    else if file == "data/wheels/W22.tsv" then demand (order == 19) "top shape"
    else demand (order ≤ 19) "order too large"
    let mut k := 0
    for i in [:7] do
      demand (r[i]! ≤ 19) "order bound"
      k := k*32+r[i]!
    demand (k == canonical r[0]! (r.extract 1 7) && !a.contains k) "duplicate or noncanonical W"
    a := a.insert k r[7]!
  return a

def value (a : Std.HashMap Nat Nat) (k : Nat) : Check Nat := do
  let some v := a.get? k | throw (s!"missing key {k}")
  return v

def readRows (p : String) : Check (Array (Array Nat)) := do
  let mut r := #[]
  for l in (← readFile p).trimAscii.toString.splitOn "\n" do
    r := r.push (← parseLine l)
  return r

def readTable (p : String) : Check (Std.HashMap Nat Nat) := tableW p

/-- Read one order from a file of tagged, blank-line separated blocks. -/
def readBatch (name : String) (m : Nat) : Check (Array (Array Nat)) := do
  let path := s!"data/aggregate/{name}.txt"
  let raw := (← readFile path).replace "\r\n" "\n"
  let mut rows := #[]
  for block in raw.trimAscii.toString.splitOn "\n\n" do
    let lines := (block.splitOn "\n").toArray
    if lines[0]! == s!"@{m}" then
      demand rows.isEmpty s!"repeated order {m} in {path}"
      for i in [1:lines.size] do rows := rows.push (← parseLine lines[i]!)
  demand (!rows.isEmpty) s!"missing order {m} in {path}"
  return rows

/-- Sum over both parts of a marked point. -/
def marked (w : Std.HashMap Nat Nat) (m l r d u : Nat) : Check Nat := do
  demand (m > l+r && m+d+u ≤ 20) "out-of-range marking"
  let mut total := 0
  for i in [:d+1] do
    for j in [:u+1] do
      let k := canonical (m-1-l-r) #[i,d-i,l,j,u-j,r]
      total := total + choose d i * choose u j * (← value w k)
  return total

end T22.Embedded

/-! Sparse integer certificates. Check residuals over the rationals and pivot rank modulo a prime. -/
namespace T22.Embedded.Matrix

abbrev Row := Array (Nat × Int)
abbrev QRow := Array (Nat × Int × Nat)

def checkOk (t : Bool) (msg : String) : Check Unit := do
  if !t then throw (msg)

def asInt (s : String) : Check Int := do
  let some x := s.toInt? | throw (s!"bad integer {s}")
  return x

def asNat (s : String) : Check Nat := do
  let some x := s.toNat? | throw (s!"bad natural {s}")
  return x

def wordsOf (s : String) : Array String := s.trimAscii.toString.splitOn " " |>.toArray

def readSparse (n : Nat) (w : Array String) (off : Nat := 0) : Check QRow := do
  let len ← asNat w[off]!
  checkOk (w.size == off+1+2*len) "row length"
  let mut r : QRow := #[]
  let mut minCol := 0
  for i in [:len] do
    let j ← asNat w[off+1+2*i]!
    checkOk (minCol ≤ j && j ≤ n) "non-ascending or invalid column"
    minCol := j+1
    let z := (w[off+2+2*i]!.splitOn "/").toArray
    checkOk (z.size == 1 || z.size == 2) "bad fraction"
    let a ← asInt z[0]!
    let b ← if z.size == 1 then pure 1 else asNat z[1]!
    checkOk (b > 0 && a != 0) "invalid sparse entry"
    r := r.push (j,a,b)
  return r

def integers (r : QRow) : Check Row := do
  let mut out : Row := #[]
  for (j,x,d) in r do
    checkOk (d == 1) "integral input required"
    out := out.push (j,x)
  return out

def prime : Nat := 1000000007

def invMod (a : Nat) : Check Nat := do
  let mut v := 1
  let mut b := a
  let mut e := prime - 2
  for _ in [:32] do
    if e%2 == 1 then v := v*b%prime
    e := e / 2
    b := b*b%prime
  checkOk (a*v%prime == 1) "not invertible"
  return v

-- Project the original integer equations onto the claimed independent columns.
-- Construct a triangular basis by forward elimination, without reading GPU results.
def lowerRank (n : Nat) (rows : Array Row) (cols : Array Nat) : Check Nat := do
  let r := cols.size
  let mut idx := Array.replicate (n+1) r
  for i in [:r] do idx := idx.set! cols[i]! i
  let mut basis : Array (Array (Nat × Nat)) := Array.replicate r #[]
  let mut count := 0
  for row in rows do
    let mut v := Array.replicate r 0
    for (j,x) in row do
      let c := idx[j]!
      if c < r then v := v.set! c (x % (prime : Int)).toNat
    for j in [:r] do
      let a := v[j]!
      if a == 0 then continue
      let b := basis[j]!
      if b.isEmpty then
        let h ← invMod a
        let mut w := #[]
        for k in [j:r] do
          if v[k]! != 0 then w := w.push (k, v[k]!*h%prime)
        basis := basis.set! j w
        count := count + 1
        break
      for (k,u) in b do v := v.set! k ((v[k]!+prime-(u*a%prime))%prime)
    if count == r then break
  return count

def residual (n : Nat) (d : Int) (basis : Array Row) (a : Row) : Array Int := Id.run do
  let mut v := Array.replicate (n+1) (0 : Int)
  for (i,x) in a do
    v := v.set! i (v[i]! + x*d)
    for (k,y) in basis[i]! do v := v.set! k (v[k]! - x*y)
  return v

def audit (file : String) : Check Unit := do
  let lines := ((← readFile file).trimAscii.toString.splitOn "\n").toArray
  let head := wordsOf lines[0]!
  let n ← asNat head[0]!
  let m ← asNat head[1]!
  let r ← asNat head[2]!
  checkOk (head.size == 3 && r ≤ n && r ≤ m && lines.size == m+r+3) "matrix shape"
  checkOk (n == 773 && m == 1546 && r == 687) "unexpected certificate size"
  let mut rows : Array Row := #[]
  for i in [:m] do rows := rows.push (← integers (← readSparse n (wordsOf lines[i+1]!)))
  let obj ← integers (← readSparse n (wordsOf lines[m+1]!))
  let goal ← readSparse n (wordsOf lines[m+r+2]!)
  let mut e : Array Row := Array.replicate (n+1) #[]
  let mut cols := #[]
  let mut denom := 1
  for i in [:r] do
    let w := wordsOf lines[m+2+i]!
    let j ← asNat w[0]!
    let row ← integers (← readSparse n w 1)
    checkOk (row.size > 0 && row[0]!.1 == j && j < n && e[j]!.isEmpty) "pivot"
    denom := Nat.lcm denom row[0]!.2.natAbs
    e := e.set! j row
    cols := cols.push j
  for (_,_,b) in goal do denom := Nat.lcm denom b
  let d : Int := denom
  let mut basis := e
  for j in cols do
    let row := e[j]!
    let h := d / row[0]!.2
    checkOk (h*row[0]!.2 == d) "bad scale"
    for (k,_) in row do checkOk (k == j || e[k]!.isEmpty) "cross pivot"
    basis := basis.set! j (row.map fun (k,x) => (k,x*h))
  for i in [:m] do
    let v := residual n d basis rows[i]!
    checkOk (v.all (· == 0)) s!"equation {i} has a nonzero residual"
  let z := residual n d basis obj
  let mut y := Array.replicate (n+1) (0 : Int)
  let mut count := 0
  for (k,x,b) in goal do
    checkOk (e[k]!.isEmpty && denom%b == 0) "expected residual"
    if k < n then count := count+1
    y := y.set! k (x*(d / b))
  checkOk (z == y && count > 0) "target mismatch or zero target"
  let k ← lowerRank n rows cols
  checkOk (k == r) "rank check failed"

end T22.Embedded.Matrix

/-! Check the modular columns and labelling factors for all completed batches. -/
namespace T22.Embedded.Direct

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

def checkBatch (bch : Batch) : Check Unit := do
  let name := bch.name
  let m := bch.m
  let scale := if m == 12 then 27720^2 else if m == 11 then 27720 else 1
  let mut data : Std.HashMap Nat Nat := {}
  let lines ← readFile s!"data/direct/{name}.tsv"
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
  let residues ← parseLine (← readFile s!"data/residues/{name}-mods.in")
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
          let some w := data[code]? | throw (s!"missing orbit in {name}")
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

def run : Check Unit := do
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

end T22.Embedded.Direct

/-! Tie the certificates together by the seven block sizes of each wheel.
The linear system and the minimum-layer computation use different row orders. -/
namespace T22.Embedded.Link

def loadWheels : Check (Std.HashMap Nat Nat) := do
  let mut w ← tableW "data/wheels/low.tsv"
  let top ← tableW "data/wheels/W22.tsv"
  demand (w.size == 43130 && top.size == 15497) "wheel table size"
  for (k,v) in top do
    demand (!w.contains k) "overlapping wheel tables"
    w := w.insert k v
  for (k,v) in (← tableW "data/wheels/known.tsv") do
    demand (v == (← value w k)) "inconsistent known wheel"
  return w

def byShape (w : Std.HashMap Nat Nat) (z : Array Nat) : Check Nat := do
  demand (z.size == 7 && z.foldl (· + ·) 0 == 19) "wheel label"
  return ← value w (canonical z[0]! (z.extract 1 7))

def check (w : Std.HashMap Nat Nat) : Check (List Nat) := do
  let sol ← readRows "data/certificates/solution.in"
  demand (sol.size == 4 && sol[0]! == #[topologyCount, posetCount]) "answer mismatch"
  demand (sol[1]! == posetCounts.toArray.extract 0 22) "earlier counts"
  let header ← readRows "data/layers/layer22.in"
  demand (header[0]! == #[22, topologyCount, posetCount]) "layer header"
  demand (header[1]! == posetCounts.toArray && header[2]! == minimumLayers.toArray) "layer inputs"
  let printed := ((← readFile "data/layers.tsv").trimAscii.toString.splitOn "\n").toArray
  demand (printed.size == 23) "minimum layer table size"
  for k in [1:23] do
    let row := (printed[k]!.trimAscii.toString.splitOn "\t").toArray
    demand (row == #[toString k, toString minimumLayers.toArray[k]!]) s!"minimum layer {k}"
  let ids ← readRows "data/certificates/columns.tsv"
  demand (ids.size == 773 && sol[2]!.size == 774 && sol[2]![773]! == 1) "solution dimensions"
  let mut used : Std.HashSet Nat := {}
  for j in [:ids.size] do
    let z := ids[j]!
    demand ((← byShape w z) == sol[2]![j]!) s!"coordinate {j}"
    used := used.insert (canonical z[0]! (z.extract 1 7))
  demand (used.size == ids.size) "duplicate coordinate"

  let mut tables : Std.HashMap String (Std.HashMap Nat Nat) := {}
  let top ← tableW "data/wheels/W22.tsv"
  let mut allKeys : Std.HashSet Nat := {}
  let mut topKeys : Std.HashSet Nat := {}
  let mut totalTop := 0
  let mut total := 0
  for name in ["arm13","corner13","fourcap","core6","core7","ten19",
      "four","eleven3","ten7","reuse710","fiveextra","eleven4","eleven6","twelve4",
      "nine8","eight9","twelve5","eight10","ten8","prof1244","prof1235"] do
    let data ← readTable s!"data/direct/{name}.tsv"
    for (k,v) in data do
      demand (v == (← value w k)) s!"direct count in {name}, key {k}"
      allKeys := allKeys.insert k
      if top.contains k then
        totalTop := totalTop + 1
        topKeys := topKeys.insert k
      total := total + 1
    tables := tables.insert name data

  let plan := ((← readFile "data/certificates/target-plan.in").trimAscii.toString.splitOn "\n").toArray
  let mult := Matrix.wordsOf plan.back!
  let rows := ((← readFile "data/certificates/target-plan.tsv").trimAscii.toString.splitOn "\n").toArray
  demand (rows.size == 161 && sol[3]!.size == rows.size && mult.size == 1546 + rows.size) "plan shape"
  for i in [:rows.size] do
    let parts := (rows[i]!.trimAscii.toString.splitOn "\t").toArray
    demand (parts.size == 2 && parts[1]! == mult[1546+i]!) s!"multiplier {i}"
    let args := Matrix.wordsOf parts[0]!
    let x ← if args.size == 4 && args[1]! == "mark" then do
      demand (args[0]! == "core6" || args[0]! == "core7") "mark family"
      let g := if args[0]! == "core6" then 6 else 7
      marked w (18-g) (← Matrix.asNat args[2]!) (← Matrix.asNat args[3]!) 2 g
    else do
      demand (args.size == 8) "direct identifier"
      let some data := tables.get? args[0]! | throw ("missing family")
      let z ← (args.extract 1 8).mapM Matrix.asNat
      byShape data z
    demand (x == sol[3]![i]!) s!"additional statistic {i}"
  return [top.size, tables.size, total, allKeys.size, totalTop, topKeys.size]

end T22.Embedded.Link

/-! Recover minimum strata from dihedral orbits and check the Stirling transform via surjections. -/
namespace T22.Embedded.Layers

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

def tripleScores : Check (Array (Nat × Nat × Nat × Int)) := do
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
          | _ => throw ("triple shape")
        ts := ts.push (i,j,l,v)
  demand (ts.size == 84) "triple total"
  return ts

def stratum (N : Nat) : Check (Nat × Nat) := do
  let mut r := #[]
  for l in (← readFile s!"data/layers/layer{N}.in").trimAscii.toString.splitOn "\n" do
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
  return (sum, allT)

end T22.Embedded.Layers

/-! Invert the two set-partition transforms by increasing total size. -/
namespace T22.Embedded.Twins

def run : Check Unit := do
  let N := 22
  let f := (← readFile s!"data/layers/layer{N}.in").trimAscii.toString.splitOn "\n" |>.toArray
  let p ← parseLine f[1]!
  let header ← parseLine f[0]!
  demand (p.size == N+1 && header.size == 3 && header[0]! == N && header[2]! == p[N]!) "poset sizes"
  let mut levels : Array (Array Nat) := #[]
  for l in (← readFile "data/layers/earlier-minima.in").trimAscii.toString.splitOn "\n" do
    levels := levels.push (← parseLine l)
  demand (levels.size == 20) "small minimum rows"
  for h in [20:N+1] do
    let x := ((← readFile s!"data/layers/layer{h}.in").trimAscii.toString.splitOn "\n").toArray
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
  demand (checked == 276) "minimum layers"

end T22.Embedded.Twins

/-! Nine marked extension counts on thirteen labels. -/
namespace T22.Embedded.Arm13

def verify (W D : Std.HashMap Nat Nat) (m : Nat) : Check Unit := do
  let rs ← readBatch "arm13" m
  let n := (#[0,0,0,0,0,0,0,0,16999,183231,2567284,48659250,1226063686] : Array Nat)[m]!
  let sc := 27720^(m-10)
  demand (rs.size == 10 && rs[0]! == #[m,sc,n,sc*(← value W (canonical m #[0,0,0,0,0,0])),sc*(← value W (canonical m #[3,0,0,0,0,0]))]) "input mass"
  let table := if m == 12 then D else W
  let mut h := 0
  let rows : Array (Array Nat) := #[#[0,3,2,3,2,0],#[0,3,3,3,2,0],#[0,3,2,2,2,1],
    #[2,3,2,2,0,1],#[2,3,3,2,0,1],#[3,3,1,2,0,1],#[4,3,0,2,0,1],#[0,2,0,2,4,2],#[0,2,1,2,3,2]]
  for z in rows do
    let p := z[0]! + z[4]!
    let b := z[2]!
    let c := m+1-p-b
    let v ← value table (canonical c z)
    let unit := if p == 2 then 1 else 12
    for d in [:p] do
      demand ((p*unit) % (1+d) == 0) "marked maximum"
    let den := factorial c * factorial (p-1) * factorial b
    let t := rs[h+1]!
    demand (v > 0 && t.size == 2 && t[0]! == h && t[1]! * den == v * sc * unit * factorial m) "label sum"
    h := h+1
  demand (h == 9 && (m < 12 || D.size == h)) "coverage"

def run (w : Std.HashMap Nat Nat) : Check Unit := do
  let results ← readTable "data/direct/arm13.tsv"
  for m in [8, 9, 10, 11, 12] do verify w results m

end T22.Embedded.Arm13

/-! Pair counts grouped by two distinguished maxima. -/
namespace T22.Embedded.Corner13

def verify (W D : Std.HashMap Nat Nat) (m : Nat) : Check Unit := do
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

def run (w : Std.HashMap Nat Nat) : Check Unit := do
  let results ← readTable "data/direct/corner13.tsv"
  for m in [8, 9, 10, 11, 12] do verify w results m

end T22.Embedded.Corner13

/-! Twenty fixed-label counts with four neighbours in the designated block. -/
namespace T22.Embedded.FourCap

def verify (W D : Std.HashMap Nat Nat) (m : Nat) : Check Unit := do
  let rs ← readBatch "fourcap" m
  let n := (#[0,0,0,0,0,0,0,0,16999,183231,2567284,48659250,1226063686] : Array Nat)[m]!
  let sc := 27720^(m-10)
  demand (rs.size == 23 && rs[0]! == #[m,sc,n,sc*(← value W (canonical m #[0,0,0,0,0,0])),sc*(← value W (canonical m #[3,0,0,0,0,0]))]) "input mass"
  demand (rs[21]! == #[20,sc*(← value W (canonical m #[4,0,0,0,0,0]))]) "core extension"
  demand (rs[22]! == #[21,sc*(360360/(m+1))*(← value W (canonical (m+1) #[4,0,0,0,0,0]))]) "larger extension"
  let table := if m == 12 then D else W
  let mut h := 0
  let rows : List (Nat × Nat × Nat × Nat) := [(0,4,2,0),(0,5,2,0),(0,6,2,0),
    (1,3,2,0),(1,4,2,0),(1,5,2,0),(1,6,2,0),(1,7,2,0),
    (2,2,2,0),(2,3,2,0),(2,4,2,0),(3,1,2,0),(3,2,2,0),
    (4,0,1,1),(5,0,1,1),(6,0,1,1),(1,3,1,1),(1,4,1,1),(2,2,1,1),(2,3,1,1)]
  for (a,b,j,k) in rows do
    let p := if a == 0 then b else a
    let r := if a == 0 then 0 else b
    let c := m+1-p-r
    let v ← value table (canonical c #[a,4,b,j,0,k])
    let unit := if p ≤ 2 then 1 else if p == 3 then 2 else 420
    for d in [:p] do
      demand ((p*unit) % (1+d) == 0) "marked maximum"
    let den := factorial c * factorial (p-1) * factorial r
    let t := rs[h+1]!
    demand (v > 0 && t.size == 2 && t[0]! == h && t[1]! * den == v * sc * unit * factorial m) "label sum"
    h := h+1
  demand (h == 20 && (m < 12 || D.size == h)) "coverage"

def run (w : Std.HashMap Nat Nat) : Check Unit := do
  let results ← readTable "data/direct/fourcap.tsv"
  for m in [8, 9, 10, 11, 12] do verify w results m

end T22.Embedded.FourCap

/-! Core orders of size up to twelve with six additional labels. -/
namespace T22.Embedded.Core6

def verify (W D : Std.HashMap Nat Nat) (m : Nat) : Check Unit := do
  let rs ← readBatch "core6" m
  let n := (#[0,0,0,0,0,0,318,2045,16999,183231,2567284,48659250,1226063686] : Array Nat)[m]!
  let sc := 27720^(m-10)
  demand (rs.size == 282 && rs[0]! == #[m,sc,n,sc*(← value W (canonical m #[0,0,0,0,0,0])),sc*(← value W (canonical m #[6,0,0,0,0,0]))]) "input mass"
  let mut q := #[]
  for i in [:281] do
    let f := rs[i+1]!
    demand (f.size == 2 && f[0]! == i && f[1]! % sc == 0) "weight"
    q := q.push (f[1]! / sc)
  for t in [:6] do
    demand (q[t]! == (← value W (canonical m #[t,0,0,0,0,0]))) "extension"
  if m < 12 then
    demand (q[6]! == (← value W (canonical m #[2,0,6,0,0,0]))) "product moment"
  let mut sum := 0
  let mut equations := 0
  for l in [:12] do
    for r in [:12] do
      let v := q[7+12*l+r]!
      sum := sum+v
      demand (v == q[7+12*r+l]! && ((v == 0) == decide (l+r ≥ m))) "reflection"
      if l > r || l+r ≥ m then continue
      let den := m * choose (m-1) l * choose (m-1-l) r
      let test ← marked W m l r 2 6
      demand (v == den*test) "marked point sum"
      equations := equations + 1
  demand (sum == m*q[6]!) "number of markings"
  let table := if m == 12 then D else W
  let mut seen : Std.HashSet Nat := {}
  for b in [:5] do
    for d in [:13] do
      for x in [:2] do
        let v := q[151+26*b+2*d+x]!
        if b+d > m then
          demand (v == 0) "empty"
          continue
        let k := canonical (m-b-d) #[b,6,d,1-x,x,0]
        let den := choose m b * choose (m-b) d
        demand (v > 0 && v == den * (← value table k)) "direct"
        seen := seen.insert k
  if m == 12 then
    demand (seen.size == D.size) "missing direct"


def run (w : Std.HashMap Nat Nat) : Check Unit := do
  let results ← readTable "data/direct/core6.tsv"
  for m in [6, 7, 8, 9, 10, 12] do verify w results m

end T22.Embedded.Core6

/-! Core orders of size up to eleven with seven additional labels. -/
namespace T22.Embedded.Core7

def verify (W D : Std.HashMap Nat Nat) (m : Nat) : Check Unit := do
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


def run (w : Std.HashMap Nat Nat) : Check Unit := do
  let results ← readTable "data/direct/core7.tsv"
  for m in [7, 8, 9, 10, 11] do verify w results m

end T22.Embedded.Core7

/-! Recover five omitted classes by four degree sums and one disjoint-upset sum. -/
namespace T22.Embedded.TenSum

def checkT (W : Std.HashMap Nat Nat) (extra : Bool) (ref : Std.HashMap Nat Nat) : Check Unit := do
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
  let raw ← readFile s!"data/aggregate/tensum{t}.txt"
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


def run (w : Std.HashMap Nat Nat) : Check Unit := do
  checkT w false w
  checkT w true (← tableW "data/wheels/known.tsv")

end T22.Embedded.TenSum

/-! Verify each marked sum against its residues and the complete wheel table. -/
namespace T22.Embedded.Marks

def run (w : Std.HashMap Nat Nat) : Check Unit := do
  let input ← readFile "data/residues/marks.in"
  let lines := (input.trimAscii.toString.splitOn "\n").toArray
  let ps ← parseLine lines[0]!
  let mut prod := 1
  for p in ps do
    demand (p > 1 && Nat.gcd prod p == 1) "noncoprime moduli"
    prod := prod*p
  let p20 : Nat := 2318349898859360533546006682188851320190219
  demand (ps == T22.Embedded.Direct.moduli && prod > 12*p20) "CRT range too small"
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

end T22.Embedded.Marks

/-! Check the 319 profile cells against their marked sums. -/
namespace T22.Embedded.Profiles

open T22.Embedded.Direct (moduli limit19)

def p20 : Nat := 2318349898859360533546006682188851320190219

def batches : List (Nat × Nat × Nat × Nat × Nat) :=
  [(12,4,4,1,4),(12,3,5,1,3)]

def selected (d : Nat) : List (Nat × Nat) :=
  if d == 4 then [(0,0),(0,1),(0,2),(0,3),(1,1),(1,2),(2,2)]
  else [(0,0),(1,0),(1,1),(2,0),(2,1),(3,0)]

def batchName (m d u : Nat) : String := s!"prof{m}{d}{u}"

def run : Check Unit := do
  let mut modulus := 1
  for p in moduli do
    demand (p > 1 && Nat.gcd p modulus == 1 && Nat.gcd p 27720 == 1) "modulus error"
    modulus := modulus*p
  demand (modulus > 12*p20) "range error"
  let lines := ((← readFile "data/residues/marks.in").trimAscii.toString.splitOn "\n").toArray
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
      for line in (← readFile s!"data/direct/{name}.tsv").trimAscii.toString.splitOn "\n" do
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
    let tbl ← readFile s!"data/residues/{name}-cells.in"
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
  demand (num == 2 && checked == 319) "unknown batch"

end T22.Embedded.Profiles

/-! Evaluate the 82-term formula and independently substitute all 773 coordinates. -/
namespace T22.Embedded.Certificate

open T22.Embedded.Matrix

def nonneg (s : String) : Check (Array Int) := do
  let mut a := #[]
  for w in wordsOf s do
    a := a.push (Int.ofNat (← asNat w))
  return a

def run : Check Unit := do
  let src := "data/certificates/matrix.in"
  let plan := "data/certificates/target-plan.in"
  let answer := "data/certificates/solution.in"
  let a := ((← readFile src).trimAscii.toString.splitOn "\n").toArray
  let p := ((← readFile plan).trimAscii.toString.splitOn "\n").toArray
  let hdr := wordsOf a[0]!
  let h := wordsOf p[0]!
  checkOk (h.size == 5 && hdr.size == 3) "header"
  let n ← asNat h[0]!
  let m ← asNat h[1]!
  let k ← asNat h[2]!
  checkOk (n == 773 && m == 1546 && k == 161) "certificate dimensions"
  let den ← asInt h[3]!
  let offset ← asInt h[4]!
  checkOk (n == (← asNat hdr[0]!) && m == (← asNat hdr[1]!) && den > 0) "agreement"
  checkOk (p.size == k+2 && a.size ≥ m+2) "file lengths"
  let u := wordsOf p[k+1]!
  checkOk (u.size == m+k) "multiplier count"
  let mut val := Array.replicate (n+1) (0 : Int)
  val := val.set! n offset
  let out := ((← readFile answer).trimAscii.toString.splitOn "\n").toArray
  checkOk (out.size == 4) "solution rows"
  let results ← nonneg out[0]!
  let posets ← nonneg out[1]!
  let sol ← nonneg out[2]!
  let given ← nonneg out[3]!
  checkOk (results.size == 2 && posets.size == 22 && sol.size == n+1 && given.size == k) "solution dimensions"
  let t22 := results[0]!
  let p22 := results[1]!
  checkOk (sol[n]! == 1 && p22 > posets[21]! && t22 > p22) "positivity and constants"
  for i in [:n] do checkOk (sol[i]! > 0 && sol[i]! ≤ posets[19]!) "W outside range"
  let mut predicted := offset
  let mut nz := 0
  let mut future := 0
  for i in [:m+k] do
    let x ← asInt u[i]!
    let line := if i < m then a[i+1]! else p[i-m+1]!
    let r ← integers (← readSparse n (wordsOf line))
    let mut z := 0
    for (j,y) in r do z := z+y*sol[j]!
    if i < m then
      checkOk (z == 0) s!"old equation {i}"
    else
      checkOk (z == given[i-m]! && z > 0) s!"new value {i-m}"
      predicted := predicted+x*z
    if x != 0 then
      if i < m then nz := nz+1 else future := future+1
      for (j,y) in r do
        val := val.set! j (val[j]! + x*y)
  let mut actual := 0
  for (j,y) in (← integers (← readSparse n (wordsOf a[m+1]!))) do
    val := val.set! j (val[j]! - den*y)
    actual := actual+y*sol[j]!
  for j in [:n+1] do checkOk (val[j]! == 0) s!"coefficient {j} failed"
  checkOk (future == 82 && nz == 687) "identity support"
  checkOk (predicted == 720*den*t22 && actual == 720*t22) "final substitutions"
  checkOk (t22 % 54205282010880000 == 37041378898087071) "congruence"
  let mut stir : Array Int := #[1]
  for a in [:22] do
    let mut next : Array Int := #[0]
    for j in [:a+1] do
      next := next.push (stir[j]! + (if j < a then Int.ofNat (j+1)*stir[j+1]! else 0))
    stir := next
  let mut fromPosets := p22
  for j in [:22] do fromPosets := fromPosets + stir[j]!*posets[j]!
  checkOk (fromPosets == t22 && stir[22]! == 1) "Stirling sum"

end T22.Embedded.Certificate

namespace T22.Embedded

/-- Residue, aggregate, rank, earlier-order and arithmetic checks on the same data.
The empty result denotes a successful verification of every requested check. -/
def certificates : Check Unit := do
  let w ← Link.loadWheels
  Matrix.audit "data/certificates/matrix.in"
  Certificate.run
  for n in [20,21] do
    let _ ← Layers.stratum n
  Twins.run
  Arm13.run w
  Corner13.run w
  FourCap.run w
  Core6.run w
  Core7.run w
  TenSum.run w
  Marks.run w
  Direct.run
  Profiles.run

def compareTables : Check (List Nat) := do
  let w ← Link.loadWheels
  Link.check w

/-- Number of W22 keys, number of direct tables, total direct rows, distinct
direct keys, direct rows belonging to W22, distinct W22 keys among them.
Before reporting these counts we test every key and its full integer value. -/
theorem direct_agreement :
    compareTables.toOption = some [15497, 21, 4458, 3974, 3367, 2969] := by
  native_decide

/-- Check canonical order, orbit coverage, weighted antichain sums and all
22 minimum layers. Return the two computed totals in order P, T. -/
theorem wheel_sums :
    (Layers.stratum 22).toOption = some (T22.posetCount, T22.topologyCount) := by
  native_decide

/-- Additional cross-checks, including all 13 direct residue batches, both
profile batches, 1944 marked rows and the linear-combination certificate. -/
theorem arithmetic_certificates : certificates.toOption = some () := by
  native_decide

#print axioms direct_agreement
#print axioms wheel_sums
#print axioms arithmetic_certificates

end T22.Embedded

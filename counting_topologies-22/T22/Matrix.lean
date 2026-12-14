import Std
set_option autoImplicit false

/-! Sparse integer certificates. Check residuals over the rationals and pivot rank modulo a prime. -/
namespace T22.Matrix

abbrev Row := Array (Nat × Int)
abbrev QRow := Array (Nat × Int × Nat)

def checkOk (t : Bool) (msg : String) : IO Unit := do
  if !t then throw (IO.userError msg)

def asInt (s : String) : IO Int := do
  let some x := s.toInt? | throw (IO.userError s!"bad integer {s}")
  return x

def asNat (s : String) : IO Nat := do
  let some x := s.toNat? | throw (IO.userError s!"bad natural {s}")
  return x

def wordsOf (s : String) : Array String := s.trimAscii.toString.splitOn " " |>.toArray

def readSparse (n : Nat) (w : Array String) (off : Nat := 0) : IO QRow := do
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

def integers (r : QRow) : IO Row := do
  let mut out : Row := #[]
  for (j,x,d) in r do
    checkOk (d == 1) "integral input required"
    out := out.push (j,x)
  return out

def prime : Nat := 1000000007

def invMod (a : Nat) : IO Nat := do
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
def lowerRank (n : Nat) (rows : Array Row) (cols : Array Nat) : IO Nat := do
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

def audit (file : String) : IO Unit := do
  let lines := ((← IO.FS.readFile file).trimAscii.toString.splitOn "\n").toArray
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
  IO.println s!"Exact integer residuals verified on {m} rows, {n} unknowns. Target has {count} nonzero free terms."
  let k ← lowerRank n rows cols
  checkOk (k == r) "rank check failed"
  IO.println s!"Independent columns mod {prime} = {k}. Rational rank = {k}, with target = {k+1}, nullity = {n-k}."
  IO.println "PASS"

end T22.Matrix

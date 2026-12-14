import T22.Matrix
set_option autoImplicit false

/-! Evaluate the 82-term formula and independently substitute all 773 coordinates. -/
namespace T22.Certificate

open T22.Matrix

def nonneg (s : String) : IO (Array Int) := do
  let mut a := #[]
  for w in wordsOf s do
    a := a.push (Int.ofNat (← asNat w))
  return a

def run : IO Unit := do
  let src := "data/certificates/matrix.in"
  let plan := "data/certificates/target-plan.in"
  let answer := "data/certificates/solution.in"
  let a := ((← IO.FS.readFile src).trimAscii.toString.splitOn "\n").toArray
  let p := ((← IO.FS.readFile plan).trimAscii.toString.splitOn "\n").toArray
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
  let out := ((← IO.FS.readFile answer).trimAscii.toString.splitOn "\n").toArray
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
  IO.println s!"PASS identity in {n} variables plus the constant, nonzero weights on {nz} existing equations and {future} additional statistics, denominator {den}"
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
  IO.println s!"PASS all equations, two evaluations and Stirling sum. T(22) = {t22}, P(22) = {p22}"

end T22.Certificate

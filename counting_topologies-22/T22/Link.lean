import T22.Common
import T22.Matrix
import T22.Result
set_option autoImplicit false

/-! Tie the certificates together by the seven block sizes of each wheel.
The linear system and the minimum-layer computation use different row orders. -/
namespace T22.Link

def loadWheels : IO (Std.HashMap Nat Nat) := do
  let mut w ← tableW "data/wheels/low.tsv"
  let top ← tableW "data/wheels/W22.tsv"
  demand (w.size == 43130 && top.size == 15497) "wheel table size"
  for (k,v) in top do
    demand (!w.contains k) "overlapping wheel tables"
    w := w.insert k v
  for (k,v) in (← tableW "data/wheels/known.tsv") do
    demand (v == (← value w k)) "inconsistent known wheel"
  return w

def byShape (w : Std.HashMap Nat Nat) (z : Array Nat) : IO Nat := do
  demand (z.size == 7 && z.foldl (· + ·) 0 == 19) "wheel label"
  return ← value w (canonical z[0]! (z.extract 1 7))

def check (w : Std.HashMap Nat Nat) : IO Unit := do
  let sol ← readRows "data/certificates/solution.in"
  demand (sol.size == 4 && sol[0]! == #[topologyCount, posetCount]) "answer mismatch"
  demand (sol[1]! == posetCounts.toArray.extract 0 22) "earlier counts"
  let header ← readRows "data/layers/layer22.in"
  demand (header[0]! == #[22, topologyCount, posetCount]) "layer header"
  demand (header[1]! == posetCounts.toArray && header[2]! == minimumLayers.toArray) "layer inputs"
  let printed := ((← IO.FS.readFile "data/layers.tsv").trimAscii.toString.splitOn "\n").toArray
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
  let mut total := 0
  for name in ["arm13","corner13","fourcap","core6","core7","ten19",
      "four","eleven3","ten7","reuse710","fiveextra","eleven4","eleven6","twelve4",
      "nine8","eight9","twelve5","eight10","ten8","prof1244","prof1235"] do
    let data ← readTable s!"data/direct/{name}.tsv"
    for (k,v) in data do
      demand (v == (← value w k)) s!"direct count in {name}, key {k}"
      total := total + 1
    tables := tables.insert name data

  let plan := ((← IO.FS.readFile "data/certificates/target-plan.in").trimAscii.toString.splitOn "\n").toArray
  let mult := Matrix.wordsOf plan.back!
  let rows := ((← IO.FS.readFile "data/certificates/target-plan.tsv").trimAscii.toString.splitOn "\n").toArray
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
      let some data := tables.get? args[0]! | throw (IO.userError "missing family")
      let z ← (args.extract 1 8).mapM Matrix.asNat
      byShape data z
    demand (x == sol[3]![i]!) s!"additional statistic {i}"
  IO.println s!"PASS {ids.size} coordinates, {rows.size} named statistics and {total} direct values linked to the wheel tables"

end T22.Link

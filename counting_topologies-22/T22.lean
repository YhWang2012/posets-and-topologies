import T22.CheckFlags
import T22.Link
import T22.Layers
import T22.Twins
import T22.Arm13
import T22.Corner13
import T22.FourCap
import T22.Core6
import T22.Core7
import T22.TenSum
import T22.Marks
import T22.Profiles
import T22.Certificate
set_option autoImplicit false

/-! Run the arithmetic checks in the project directory. -/
namespace T22

def verify : IO Unit := do
  let w ← Link.loadWheels
  Link.check w
  Matrix.audit "data/certificates/matrix.in"
  Certificate.run
  for n in [20,21,22] do Layers.stratum n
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
  IO.println s!"P(22) = {posetCount}"
  IO.println s!"T(22) = {topologyCount}"
  IO.println "PASS-COMPLETE"

end T22

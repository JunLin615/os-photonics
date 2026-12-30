"""Known left-power projection and empty limits."""
from fractions import Fraction as F
from os_photonics.spot_shift import allocation

case = dict(cases=[[[0,0],[1,0],[1,0]]],weights=[1]*3,ceiling=".08",signal_floor=".9")
r = allocation(**case)
assert r["interval"] == [F(3,5),1] and r["change"] == F(1,10)
assert sum(r["left"]) == F(9,5)
assert allocation(**dict(case,signal_floor=".5"))["change"] == 0
assert allocation(**dict(case,cases=case["cases"]+[[[0,0],[0,1],[0,1]]]))["status"] == "infeasible"

tight = allocation(**case,error=".05")
assert tight["interval"] == [F(12,19),1]
assert allocation(**case,error=".11")["status"] == "infeasible"

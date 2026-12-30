"""Registered joint design under the original pilot-estimated count budget."""
import sys
from os_photonics.slit_exposure import joint_design,frames
from os_photonics.utilities import guide
from slit_commands import challenge

if __name__=="__main__":
    pilot = guide("slit_counter")["example"]
    pilot["slit"]["residual_phases"] = 64
    baseline = {k:(1e13 if k[0] in "+-" else v["events_per_unit"]) for k,v in frames(pilot).items()}
    out = joint_design(pilot,baseline,1e11,3e13)
    print(out)
    assert abs(sum(v*out["rates"][k] for k,v in out["exposure"].items())-out["budget"])<2
    challenge(False,True,out["exposure"],joint=True,bracket="--bracket" in sys.argv)

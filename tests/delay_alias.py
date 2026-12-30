import json
import subprocess
import sys
from os_photonics.delay_alias import solve

args = dict(frequency_Hz=[10,11,12], phase_turns=[.3,-.2,.3],
            radius_turns=[0]*3, delay_s=[-.5,.5], budget=20)
result = solve(**args)
assert [b["delay_s"] for b in result["branches"]] == [["-1/2"]*2, ["1/2"]*2]
assert solve(**dict(args, budget=1)) == dict(status="unresolved",tested=1,branches=None)
assert solve(**dict(args, phase_turns=[.3,-.2,.31]))["status"] == "excluded"
proc = subprocess.check_output([sys.executable,"-I","-m","os_photonics.delay_alias"],
                               input=json.dumps(args),text=True)
assert json.loads(proc) == result
# Each lift can touch the first interval, but the two later intervals
# require incompatible intercepts.
assert solve(**dict(args, delay_s=[0,0], phase_turns=[0,.1,-.1],
                    radius_turns=[.1,0,0]))["status"] == "excluded"

from os_photonics.utilities import guide
page = guide("delay_alias")
example = page["example"]
out = solve(**example)
assert len(out["branches"]) == 1
from fractions import Fraction as F
lo,hi = map(F,out["branches"][0]["delay_s"])
assert lo <= F("1.7e-12") <= hi

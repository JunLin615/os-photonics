from fractions import Fraction as F
import numpy as np
from flint import ctx
from os_photonics.delay_links import disk, exclude

for precision in (80,112):
    with ctx.workprec(precision):
        for delta in (5, -5, 0):
            lo, hi = F(-1,7), F(-1,8)
            c,r = disk(delay_s=[lo,hi],separation_Hz=delta,cap=2.,extra_turns=".002")
            for t in np.linspace(float(lo),float(hi),31):
                for err in (-.002,.002):
                    assert 2*abs(np.exp(2j*np.pi*(delta*t+err))-c)<=r
for status in ("unresolved","excluded"):
    assert exclude(calibration=dict(status=status), parent=0,child=1,port={})["status"]=="unresolved"

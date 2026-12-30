"""Post-hoc spatial and spectral resolution audit of the 35-degree case."""
import argparse
from fractions import Fraction as F
from analyzer_swap import scan, args, pilot, target, SharedMonitor
from pupil_analyzer import matrix
from pupil_roll import calibration
from os_photonics.analyzer_swap import compare
from os_photonics.pupil_budget import _span
from os_photonics.pupil_counts import prepare
from os_photonics.pupil_roll import transport

for state in ((.6,-.4,.5),(-.5,.7,.2),(.3,.2,-.7)):
    counts,_ = scan(state)
audit = compare(**counts,alpha=.025)
lab = transport(**{k:audit[k] for k in ("Q","U","projections")},alignment=calibration(35)[0])
readings = prepare(**pilot,alpha=.025)["reading_family"][0]
cfg = dict(args["assessment"],readings=readings,**{k:lab[k] for k in ("Q","U","projections")})
design = SharedMonitor(**target)
q, u = -.085332481159481, .35031181490090635
# Exact extrema of (532 s + e)/(s+d), s in [.99,1.01], |e|<=.1, |d|<=.0001.
band = _span([(532*9900+e)/(F(9900)+d) for e,d in ((-1000,1),(1000,-1))])
width = _span([F(4000,10101),F(5000,9899)])
parser = argparse.ArgumentParser()
parser.add_argument("--paired", action="store_true", help="post-hoc paired wavelength calculation")
paired = parser.parse_args().paired
for n in ((1,2,3) if paired else (1,2)):
    for bins in ((2,) if paired else (0,2,8)):
        test = design.transfer(subtiles=(n,n), source="synthetic common scale",
                               center_nm=band if bins else [532,532], fwhm_nm=width if bins else [0,0],
                               transfer_method="paired" if paired else "matrix", spectral_panels=bins or 1)
        for key in ("codes","rectangles","tiles"):
            assert test.recipe()[key] == design.recipe()[key]
        known = test.known_mask(Q=q,U=u,keep=[.95]*16)["residual_W"]
        limits = []
        for r in (0,.0001):
            out = test.assess(**cfg,shift_u=[-r,r],shift_v=[-r,r])
            limits.append(out["residual_W"])
        print(n,bins,"known",known,"aligned",limits[0],"shifted",limits[1])
        if bins:
            assert limits[1][0] <= -.00224214536 <= limits[1][1]
            assert out["status"] == ("below" if paired and n == 3 else "unresolved")
        else:
            assert out["status"] == ("below" if n==2 else "unresolved")
            mono = test

if paired:
    raise SystemExit(0)

# An explicit stop covering the lower half or upper half along u in
# each original tile. Both have parent mean .5 and different powers.
bounds = mono.known_mask(Q=q,U=u,keep=[.5]*16)["residual_W"]
samples = [0.,0.]
for i in range(32):
    for j in range(32):
        a,b = .32+.02*(i+.5)/32,.65+.02*(j+.5)/32
        h = a*a+b*b
        p = (1+(q*(a*a-b*b)+2*u*a*b)/h)/2
        t = p*matrix(532,1,h,"p")+(1-p)*matrix(532,1,h,"s")
        samples[(i%8)//4] += (t-.04)/1024
assert bounds[0] <= min(samples) < max(samples) <= bounds[1]
print("Half tiles",samples,bounds)

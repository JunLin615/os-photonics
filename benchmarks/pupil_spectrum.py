"""Retrospective Gaussian wavelength transfer with fixed pupil duty codes."""
from os_photonics.pupil_stokes import SharedMonitor
from math import sqrt, exp, log, sin, cos, pi

def material(n):
    slope = -.0002 if n>2 else -.00008
    return dict(source="synthetic linear dispersion", samples=[
        [w, n+slope*(w-532), 0] for w in [510, 532, 555]])

layers = [dict(n=material(n), thickness_nm=500/(4*sqrt(n*n-.5))) for n in [2.15,1.45]*8]
a, b = [.73,.75], [-.01,.01]
design = dict(source="synthetic two lobes", target_nm=532, pilot_nm=600,
              stack=dict(layers=layers, substrate_n=1.52), limit=.04,
              target=[dict(u=a,v=b,incident_W=.5),dict(u=b,v=a,incident_W=.5)],
              tiles=[4,4], angle_panels=16)
m = SharedMonitor(**design)
reading = dict(reading=[.947,.953], gain=[.995,1.005], offset=[-.002,.002])
assessment = dict(readings=dict(negative=reading), calibration_source="synthetic",
                  weight_error=1/510, chromatic_error=.005,
                  shift_u=[-.0001,.0001],shift_v=[-.0001,.0001])


def direct(wavelength, h, pol, scale):
    # Separate characteristic matrices. Evaluate the continuous material
    # law directly without the engine's tabulated index interpolation.
    a, b, c, d = 1., 0., 0., 1.
    for n0 in [2.15, 1.45]*8:
        n = n0-(.0002 if n0 > 2 else .00008)*(wavelength-532)
        q = sqrt(n*n-h)
        y = q if pol == "s" else n*n/q
        phase = 2*pi*q*(500*scale/(4*sqrt(n0*n0-.5)))/wavelength
        x, z = cos(phase), sin(phase)
        a, b, c, d = a*x-b*z*y, a*z/y+b*x, c*x+d*z*y, d*x-c*z/y
    air, glass = sqrt(1-h), sqrt(1.52**2-h)
    if pol == "p":
        air, glass = 1/air, 1.52**2/glass
    return 4*air*glass/((air*a+glass*d)**2+(c+air*glass*b)**2)


def replay(center, width, scale, n):
    # Orthogonal lobes and uniform survival pair each direction with
    # its axis-swapped partner. For x input their p fractions sum to 1.
    total = norm = 0.
    for k in range(4*n):
        offset = 6*((k+.5)/(4*n)-.5)
        w = exp(-4*log(2)*offset**2)
        wavelength = center+offset*width
        norm += w
        for i in range(n):
            for j in range(n):
                h = (.73+.02*(i+.5)/n)**2+(-.01+.02*(j+.5)/n)**2
                total += w*sum(direct(wavelength, h, pol, scale) for pol in ("s", "p"))/2
    return .95*(total/norm/n/n-.04)


def check(center, radius, width, tolerance, panels):
    case = dict(source="synthetic Gaussian and common film scale",
                center_nm=[center-radius, center+radius],
                fwhm_nm=[round(.8*width, 6), width],
                scale_range=[1-tolerance, 1+tolerance], spectral_panels=panels)
    transfer = m.transfer(**case)
    assert transfer.recipe()["codes"] == m.recipe()["codes"]
    report = transfer.assess(**assessment)
    fixed = transfer.known_mask(Q=1, U=0, keep=[.95]*32)
    values = [replay(center, .9*width, 1, n) for n in (6, 12)]
    for r in report, fixed:
        assert all(r["residual_W"][0] <= x <= r["residual_W"][1] for x in values)
    print("Transfer", center, radius, width, tolerance, report["residual_W"],
          report["status"], fixed["residual_W"], values)
    if tolerance:
        # Additional off-center and edge cases. The same film scale
        # applies throughout the spectrum, including shifted lines.
        for sign in (-1, 1):
            value = replay(center+sign*radius, width, 1-sign*tolerance, 6)
            assert fixed["residual_W"][0] <= value <= fixed["residual_W"][1]
    return report, fixed


nominal = m.assess(**assessment)
zero, _ = check(532, 0, 0, 0, 4)
assert zero["residual_W"] == nominal["residual_W"]
assert zero["transfer"]["unassigned_fraction"] == 0
for center, radius, tolerance in ((532, 0, 0), (532, .2, 0), (532, .2, .001),
                                  (535, .2, .001), (539, .2, .001)):
    report, fixed = check(center, radius, .5, tolerance, 4)
    assert report["status"] == ("below" if center == 532 else "unresolved")
    assert abs(report["transfer"]["unassigned_fraction"]-6.33424837e-5) < 1e-12
# Separate narrow-line comparison. Retain the broad-line unresolved results.
_, short = check(532, 0, .05, 0, 2)
_, long = check(542, 0, .05, 0, 2)
assert short["residual_W"][1] < 0 < long["residual_W"][0]
assert "transfer" not in m.recipe()
try:
    m.transfer(source="table overrun", center_nm=[555, 555], fwhm_nm=[1, 1], spectral_panels=1)
except ValueError:
    pass
else:
    raise AssertionError("no core extrapolation beyond the material data")

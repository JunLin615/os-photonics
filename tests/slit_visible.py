"""Point limit, reversal, detector uncertainty and raw-cycle integration."""
from math import cos,radians
from os_photonics.slit_visible import _pixel,_coefficients,compare
from os_photonics.slit_family import _field
from os_photonics.utilities import guide

pair = guide("slit_pair_force")["example"]
study = pair["family"]["slit"]["receiver"]["study"]
report = _coefficients(**{k:study[k] for k in ("wavelength_nm","radius_nm","n",
                                              "max_order","radius_error_nm","index_radius")})
for t in (0.,37.5,90.,180.):
    row = [cos(radians(m*t)) for m in range(13)]
    for j in (0,1):
        z = -.4+.61j
        center,r,d,e = _pixel(report,row,[0.]*13,1.,j,z,0.)
        ref = _field(report,z,t,j,0,0,0)
        assert max(abs(x-y) for x,y in zip((center,r,d),ref))<1e-13
        perturbed = _pixel(report,row,[.001]*13,1.001,j,z,.003)
        actual = _field(report,z+.003j,t,j,0,0,0)
        assert abs(1.001*actual[0]-center)<perturbed[-1]
raw = pair["direct"]
keys = ("source","wavelength_nm","irradiance_W_m2","readings","pilots","mask_monitor","drive",
        "alpha","matched","stationary","ideal_steps","independent_poisson","field_margin","half_deg")
scan = {k:raw[k] for k in keys}
args = dict(family=pair["family"],matched=True,alpha=.05,error=.0001001,
            scans=[scan],gain_radius=1e-5)
out = compare(**args)
assert set(out["scores"])=={"S1","S2","both","joint"}
assert compare(**dict(args,matched=False))["status"]=="unresolved"
try:
    compare(**dict(args,alpha=.01))
except ValueError:
    pass
else:
    raise AssertionError("missing combined allocation")

# An independently shared annular transfer cannot use the visible calibration.
ring_keys = ("forward","backward","annuli_deg","ramps","legendre","annular_power","field_margin")
ring = dict(alpha=raw["alpha"],**{k:raw[k] for k in ring_keys})
full = dict(args,annuli=[ring],gain_radius=.001,annular_radius=0.)
direct = compare(**full)
assert direct["scores"]["annular"]["signed_lower"]>1e-4
assert len(direct["annuli"][0])==2
try:
    compare(**dict(full,alpha=.014))
except ValueError:
    pass
else:
    raise AssertionError("missing annular allocation")

try:
    compare(**dict(full,annular_gain="shared"))
except ValueError:
    pass
else:
    raise AssertionError("accepted unequal radii for a shared multiplier")
shared = compare(**dict(full,annular_gain="shared",annular_radius=.001))
assert shared["status"]=="unresolved"

from os_photonics.slit_visible import _children,_local
from cmath import exp

children = _children(study)
assert len(children)==8
R,N = study["radius_nm"],complex(*study["n"])
dr,dn = study["radius_error_nm"],study["index_radius"]
for i in range(100):
    x,u = 2*i/99-1,exp(.37j*i)
    r,n = R+dr*x,N+dn*u
    covered = False
    for child in children:
        local = child["coefficient_range"]
        a = (r-child["radius_nm"])/local["radius_error_nm"]
        z = (n-complex(*child["n"]))/local["index_radius"]
        if abs(a)<=1 and abs(z)<=1:
            covered = True
            b,p,q = _local(study,child,[.1,.4,.3,.8])
            assert abs(b-p*a-(q*z).real-(.1-.4*x-((.3+.8j)*u).real))<1e-11
    assert covered
assert _children(dict(study,n=[1.5,0])) is None

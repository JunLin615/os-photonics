"""Check transfer convention, absolute disk scaling and risk aggregation."""
from os_photonics.slit_registration import solve,_scaled
from os_photonics.utilities import guide
from os_photonics.slit_pole_ports import solve as read


case = guide("slit_pair_force")["example"]
raw = case["direct"]
s = read(**raw)
pole = {k:_scaled(v,-1j) for k,v in s["force"]["point_disks"].items()}
scan = dict(alpha=raw["alpha"],source="synthetic",wavelength_nm=532,irradiance_W_m2=1000,
            drive=s["drive"],**pole)
def frame(y):
    counts = [[round(1e12*abs(y+s*r)**2/2) for s in (1,-1)] for r in (1,1j,-1,-1j)]
    return dict(reference=1,events_per_unit=1e12,counts=counts,saturated=False)
monitor = dict(forward=frame(1),reverse=frame(1j),source="synthetic",transfer=1e-5,
               matched=True,stationary=True,ideal_steps=True,independent_poisson=True,alpha=.01)
args = dict(family=case["family"],scans=[scan],monitor=monitor,alpha=.05,matched=True,
            pole_error=.0001001)
out = solve(**args)
assert out["status"]=="excluded" and not out["force_used"]
assert out["normalized"][0]==s["force"]["point_disks"]
assert _scaled(dict(center=[2,4],radius=2),2j)==dict(center=[2,-1],radius=1)
assert solve(**dict(args,matched=False))["status"]=="unresolved"
try:
    solve(**dict(args,alpha=.02))
except ValueError:
    pass
else:
    raise AssertionError("missing monitor allocation")

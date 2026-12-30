"""Installed analytic kernel tests with no analysis dependencies."""
from os_photonics import solve
from os_photonics.utilities import guide
from os_photonics.slit_gain import search, mirrored_floor
from os_photonics.slit_direction import interval

q = guide("slit_force")["example"]
model = dict(task="radialsphere",layers=q["layers"],source="synthetic",angles_deg=[45,90],
             counter=dict(amplitude=[0,1]),force_irradiance_W_m2=1000,wavelength_nm=532,slit_half_deg=1)
slits = [r["result"]["standing"]["slit"] for r in
         solve([dict(model,slit_slope=s) for s in (-1,0,1)])]
for i,t in enumerate(model["angles_deg"]):
    for key in ("S1","S2"):
        low,mid,high = [complex(*r["angular"][i][key]) for r in slits]
        assert abs(low+high-2*mid)<1e-14 and abs(high-low)>1e-5
slit = slits[-1]
row = dict(angle_deg=45,channel="S1",observed=slit["angular"][0]["S1"],error=1e-10)
settings = dict(channels=[row],gain_center=[1,0],gain_error=0,offset_deg=[0,0])
assert search(slit=slit,**settings)["status"]=="not_excluded"
assert search(slit=slits[1],**settings)["status"]=="excluded"
try:
    mirrored_floor(slit=slit,channel="S1",pairs=[{},{}],offset_limit_deg=0,gain_cap=1)
except ValueError:
    pass
else:
    raise AssertionError("mirrored weights require symmetric receiver")
request = guide("slit_direction")["example"]
baseline = request["study"]
def upper(**updates):
    return interval(**dict(request,study=dict(baseline,**updates)))["conditional_N"][1]
assert upper(slope_error=.01)<0<upper(slope_error=.01,shared_slope=False)
try:
    upper(slit_slope=-.99,slope_error=.02)
except ValueError:
    pass
else:
    raise AssertionError("accepted negative electric weights")

# Independent Simpson integration, including h=m^-1*tau so one
# exponential component has exactly zero frequency.
from math import radians
for phase in (radians(1),-.3):
    m = 32
    taps = [45+(2*j/m-1) for j in range(m+1)]
    shifted,points = solve([dict(model,slit_slope=.6,slit_phase_rad=phase),dict(model,angles_deg=taps)])
    analytic = shifted["result"]["standing"]["slit"]["angular"][0]
    nodes = points["result"]["standing"]["angular"]
    from cmath import exp
    for key in ("S1","S2"):
        total = 0j
        for j,row in enumerate(nodes):
            x = 2*j/m-1
            weight = 1 if j in (0,m) else 4 if j%2 else 2
            total += weight*(1+.6*x)*exp(1j*phase*x)*complex(*row[key])/(3*m)
        assert abs(total-complex(*analytic[key]))<1e-8

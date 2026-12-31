"""Driven joint closure against dense feedback and an analytic single-pixel path."""
import numpy as np
from os_photonics import space_field as sf


def pairs(x):
    return np.stack((x.real,x.imag), axis=-1).tolist()


def close(x, y):
    np.testing.assert_allclose(x, y, atol=2e-13, rtol=1e-10)


a, _, b = sf.example()["windows"]
s = np.kron([[1j,1],[1,1j]], np.eye(2))/np.sqrt(2)
screen = dict(center_nm=[0,0,10000], axes=a["axes"], pitch_nm=500, shape=[4,3],
              scattering=pairs(s))
other = dict(screen, center_nm=[0,0,20000])
b = dict(b, center_nm=[0,0,30000])
args = dict(windows=[a,b], wavelength_nm=1000, screens=[screen,other],
            drive=[[1,0],[0,.25]], returns=pairs(.4*np.eye(2)), samples=True)
ref = sf.solve(**args)
result = sf.solve(**args, iteration=dict(rtol=1e-13), tile=5)
assert result["status"] == "solved" and result["S"] is None
assert result["intercept_upper_bound"] >= ref["max_intercept_fraction"]
for key in ("received","net_drive_W","uncaptured_W","screen_deficit_W","unreturned_W"):
    close(result[key], ref[key])
for x, y in zip(result["screens"],ref["screens"]):
    for key in ("incident_sqrt_W","outgoing_sqrt_W"):
        close(x[key], y[key])
assert sf.solve(**args, iteration=dict(cycles=1,restart=1))["status"] == "unresolved_return"
print("two splitters", result["iterations"], result["residual_sqrt_W"], result["closure_delta_W"])

# A fully populated arbitrary complex source in place of any external modes.
# Normalize once to compare with one unit modal channel, including shadow.
def raw(w, shape):
    return {k:v for k,v in dict(w,shape=shape).items() if k != "modes"}


rng = np.random.default_rng(45)
x = rng.normal(size=(4,5,2))+1j*rng.normal(size=(4,5,2))
x /= np.linalg.norm(x)
detector = raw(b,[3,3])
source = raw(a,[5,4])
stop = dict(screen, scattering=pairs(.6*s))
request = dict(windows=[source,detector,detector], wavelength_nm=1000,
               iteration={}, samples=True, screens=[stop])
out = sf.solve(**request, drive=[], illumination=[pairs(x),None,None])
mode = dict(a,modes=pairs(x[None]))
u = np.zeros((1,3,3,2))
u[0,1,1,0] = 1
d = dict(b,modes=pairs(u))
check = sf.solve(**dict(request,windows=[mode,d,d],iteration=None),drive=[[1,0],[0,0],[0,0]])
close(out["windows"][1]["field_sqrt_W"], check["windows"][1]["field_sqrt_W"])
assert out["windows"][2]["intercepted_W"] == 0 and out["absorbed_W"] is None
assert out["screen_deficit_W"] > 0
close(sum(w["unresolved_mode_W"] for w in out["windows"])+out["uncaptured_W"]
      +out["closure_delta_W"]+out["unreturned_W"]+out["screen_deficit_W"], 1)

# 4096 pixels, >4 GiB just to store one dense complex feedback operator.
wide = dict(screen,shape=[64,64],pitch_nm=100,center_nm=[0,0,15000])
big = sf.solve(windows=[a,b], wavelength_nm=1000, screens=[wide],
               drive=[[1,0],[0,0]], iteration={},tile=256)
assert big["status"] == "solved" and big["pixel_components"] == 16388
assert 0 < big["windows"][1]["intercepted_W"] < 1
print("4096 pixels", big["windows"][1]["intercepted_W"], big["intercept_upper_bound"])
# No clipping on a coarse overcoupled pair.
coarse = dict(a, pitch_nm=1e6)
assert sf.solve(windows=[coarse,b], wavelength_nm=1000, drive=[[1,0],[0,0]],
                iteration={})["status"] == "unresolved_interception"

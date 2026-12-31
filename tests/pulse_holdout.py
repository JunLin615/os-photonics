"""Equal spectral powers can fail an independent time-domain challenge."""
import numpy as np
from os_photonics.pulse_ensemble import fit,validate

n = 9
grid = dict(clock="synthetic clock",planes="front x,y to exit x,y",
            omega0_rad_fs=3.,domega_rad_fs=.01)
basis = [[[1,0],[0,0]],[[0,0],[1,0]]]
training = [dict(id="cal",weight=1,incident=[basis]*n,outgoing=[basis]*n)]
model = fit(source="synthetic identity",trials=training,**grid)
x = [[[1e-8,0],[0,1e-8]]]*n
rows = [dict(id=str(i),weight=i,outgoing=(np.array(x)*(-1)**i).tolist(),
             error_sqrt_J_m=[1e-13]*n) for i in (1,2)]
args = dict(source="synthetic independent pulse records",observations=rows,amplitudes=x,**grid)
def check(limit):
    return validate(model,limits_W_m=[limit]*4,**args)
assert check(1e-3)["status"]=="pass"
assert check(1e-7)["status"]=="unresolved"
rows[1]["outgoing"] = [np.multiply(pair,(-1)**i).tolist() for i,pair in enumerate(x)]
result = check(1e-3)
assert result["status"]=="fail"
assert abs(result["observed_energy_J_m"]-result["prediction"]["energy_J_m"])<1e-29
t = np.arange(n)-n//2
direct = np.exp(-2j*np.pi*np.outer(t,t)/n) @ ((-1.)**np.arange(n))
scale = 2e-16/(2*np.pi/.01*1e-15)
expected = scale*(n*n*(t==0)+2*abs(direct)**2)/3
np.testing.assert_allclose(np.array(result["observed_stokes_W_m"])[:,0],expected)
print(result["observed_energy_J_m"],result["peak_abs_error_W_m"])
for key,value in (("id","cal"),("id","1"),("error_sqrt_J_m",[-1]*n)):
    before = rows[1][key]
    rows[1][key] = value
    try:
        check(.01)
    except ValueError:
        pass
    else:
        raise AssertionError(key)
    rows[1][key] = before

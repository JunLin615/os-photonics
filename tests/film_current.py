"""Independent complex analyzer with an interior spectral peak and shared dark."""
from itertools import product
import numpy as np
from os_photonics import film_tensor, film_instrument, workflow

waves, angles = [599.,600.,601.], [-1.,1.]
basis = [(0,0),(1,0),(0,1),(1,1),(1,1j)]
def power(w,a,s,p):
    scale = (1 if w==600 else .5)*(1+.1*a)
    return scale*(abs(s+1j*p)**2+.2*abs(p)**2)
rows = []
for w,a,(s,p) in product(waves,angles,basis):
    ray = dict(wavelength_nm=w,angle_deg=a,sp_sqrt_W=[[s,0],[p.real,p.imag]])
    rows.append(dict(id=str(len(rows)),split="fit",kind="synthetic",sigma_A=.0001,
                     current_A=.03+power(w,a,s,p),rays=[ray]))
model = film_instrument.calibrate(wavelengths_nm=waves,angles_deg=angles,source="synthetic",
                                   port="transmission",observations=rows)
state = dict(layers=[],wavelength_nm=[599,601],angle_deg=[-1,1],
             incident=[[1,0],[0,.4],[0,0],[0,0]])
bounds = film_tensor.current_range(model,[state,state])
# Even identical media have independent transfer disks for uncertain port bases.
assert bounds["current_range_A"][0] <= .03+2*power(599,-1,1,.4j)
assert bounds["current_range_A"][1] >= .03+2*power(600,1,1,.4j)
fixed = film_tensor.current_range(model,[dict(state,angle_deg=0)]*2)
np.testing.assert_allclose(fixed["current_range_A"],
                           [.03+2*power(w,a,1,.4j) for w,a in [(599,0),(600,0)]])
film = dict(n_u=[1.8,.03],n_v=1.5,n_z=1.7,axis_deg=35,tilt_deg=15,
            thickness_nm=[60.,60.01],group="A")
state.update(layers=[film],wavelength_nm=[599.99,600.01],angle_deg=[-.01,.01])
settings = dict(states=[state,state],model=model,process={"A":{"scale":1.1}})
r = workflow.solve(steps=[dict(id="check",call="film_tensor.current_range",arguments=settings)])["results"]["check"]
lo,hi = r["current_range_A"]
for w,a,t in product([599.99,600.,600.01],state["angle_deg"],film["thickness_nm"]):
    out = film_tensor.solve([dict(film,thickness_nm=t*1.1)],wavelength_nm=w,angle_deg=a,
                            incident=state["incident"])["outgoing"][2:]
    ray = dict(wavelength_nm=w,angle_deg=a,sp_sqrt_W=out)
    direct = film_instrument.read(model,[ray,ray])
    assert lo <= direct["current_A"] <= hi
    assert direct["calibration_sigma_A"] <= r["calibration_sigma_upper_A"]
bad = dict(state,wavelength_nm=[600,602])
assert film_tensor.current_range(model,[state,bad])["missing_indices"] == [1]
print(bounds,r)

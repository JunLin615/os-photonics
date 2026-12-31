"""Cross-frequency trials against direct polarized pulse synthesis."""
import numpy as np
from os_photonics import solve
from os_photonics.pulse_ensemble import fit,propagate

n = 17
grid = dict(omega0_rad_fs=3.,domega_rad_fs=.01)
pulse = dict(amplitudes=[[[1e-8,0],[0,1e-8]] for _ in range(n)],**grid)
trials = []
expected = np.zeros((n,4))
for axis,weight in ((0,1),(45,2)):
    layer = dict(axis_deg=axis,n_u=1.2,n_v=1.7,thickness_nm=380)
    r = solve(dict(task="polarpulse",solver="anisotropic",stack=dict(layers=[layer]),**pulse))["result"]
    expected += weight/3*np.asarray(r["transmitted"]["stokes_W_m"])
    trials.append(dict(id=str(axis),weight=weight,incident=[[[[1,0],[0,0]],[[0,0],[1,0]]]]*n,
                       outgoing=[np.swapaxes(b["t"],0,1).tolist() for b in r["bins"]]))
data = dict(source="synthetic rotated films",clock="common input",planes="front to exit T",
            trials=trials,**grid)
full = fit(**data)
result = propagate(full,**pulse)
np.testing.assert_allclose(result["stokes_W_m"],expected,atol=2e-14)
assert abs(result["parseval_error_J_m"])<1e-14*result["energy_J_m"]
sparse = fit(**data,fit_bins=list(range(0,n,2)))
assert sparse["holdout_bins"]==list(range(1,n,2))
error = max(max(np.array(t["residual_sqrt_J_m"])[1::2]) for t in sparse["trials"])
relative = np.linalg.norm(propagate(sparse,**pulse)["stokes_W_m"]-expected)/np.linalg.norm(expected)
print(error,relative)
assert 0<relative<.002
# Equal marginal Jones power and different cross-frequency correlations.
identity = [[[1,0],[0,0]],[[0,0],[1,0]]]
trials[:] = [dict(id=str(k),weight=1,incident=[identity]*n,
                  outgoing=[(np.array(identity)*(-1)**(i*k)).tolist() for i in range(n)])
             for k in (0,1)]
mixed = propagate(fit(**data),**pulse)
assert np.isclose(mixed["stokes_W_m"][n//2][0]/(2*n**2*1e-16/(2*np.pi/.01*1e-15)),
                  (1+1/n**2)/2)
trials[0]["incident"] = [[identity[0]]*2]*n
assert fit(**data)["status"]=="unresolved"

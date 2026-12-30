"""Independent LP on dark, gain and stored signal."""
import numpy as np
from scipy.optimize import linprog
from os_photonics.memory_fit import compatible

rng = np.random.default_rng(3751)
for _ in range(160):
    t = np.arange(6)
    z = rng.uniform(-1,1,6)
    lo, hi = z-.02, z+.02
    y = z+.77*np.exp(-t/1.2)+rng.normal(size=6)*rng.uniform(0, .4)
    error = .04
    rows = [[0, .75, -1], [0, -.8, 1]]
    # gain in [.8,1.2], initial in [.75,.8], unconstrained dark.
    rhs = [0,0]
    for a,b,c,d in zip(lo,hi,t,y):
        rows.extend([[1,a,np.exp(-c/1.1)], [-1,-b,-np.exp(-c/1.3)]])
        rhs.extend([d+error, -d+error])
    lp = linprog([0]*3, A_ub=rows, b_ub=rhs, bounds=[(None,None),(.8,1.2),(None,None)])
    assert lp.status in (0,2)
    assert compatible(lower_K=lo, upper_K=hi, elapsed_s=t, tau_s=[1.1,1.3],
                      gain=[.8,1.2], initial_K=[.75,.8], readings_K=y,
                      errors_K=[error]*6) == lp.success

case = dict(lower_K=[0,1,2],upper_K=[0,1,2],elapsed_s=[0,1,2],tau_s=[1,1],
            gain=[1,1],initial_K=[0,0],errors_K=[0]*3)
assert compatible(**case, readings_K=[2,3,4])
assert not compatible(**case, readings_K=[2,3,5])

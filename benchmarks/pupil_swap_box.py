"""Independent log-coordinate LP checks of the swap rectangle."""
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog
from os_photonics.pupil_swap_power import _box


rng = np.random.default_rng(493)
ok = 0
for i in range(200):
    box = np.sort(rng.uniform(.01,3,(3,2)),axis=1)
    v = F(str(rng.uniform(.01,.999)))
    p = float((1+v)/(1-v))
    rows = [(None,s,tuple(F(str(t)) for t in b),(F(1),F(1)),None)
            for s,b in zip([1,-1],box[:2])]
    fit = _box(rows,tuple(F(str(t)) for t in box[2]),v)
    for axis in range(3):
        for side in (0,1):
            vec = np.array([[1,0],[0,1],[1,-1]])[axis]*(-1)**side
            result = linprog(vec,A_ub=[[1,1],[-1,-1],[1,-1],[-1,1]],
                             b_ub=[2*np.log(box[2,1]),-2*np.log(box[2,0]),2*np.log(p),2*np.log(p)],
                             bounds=np.log(box[:2]))
            assert bool(fit)==result.success
            if fit:
                bounded,ends = fit
                value = bounded[axis][side] if axis<2 else ends[side][0]/ends[side][1]
                assert abs(np.log(float(value))-result.fun*(-1)**side)<1e-9
                ok += 1
print("Verified extrema",ok)

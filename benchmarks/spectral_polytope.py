"""Independent optional LP checks for spectral simplex clipping."""
from fractions import Fraction as F
from random import Random
from scipy.optimize import linprog

from os_photonics.pupil_spectrometer import _clip_simplex

rng = Random(771)
count = 0
for n in (4,6,8):
    for fixed in (False,True):
        # Keep one known source on a face in the equality cases.
        raw = [rng.randint(1,10) for _ in range(n)]
        if fixed:
            raw[0] = 0
        x = [F(w,sum(raw)) for w in raw]
        planes = []
        for i in range(6):
            weights = [F(rng.randint(-6,6)) for j in range(n)]
            edge = sum(a*b for a,b in zip(weights,x))
            planes.append([a-edge for a in weights])
        if fixed:
            planes.append([-a for a in planes[0]])
            planes.append([F(int(j==0)) for j in range(n)])
        vertices = _clip_simplex(planes,n)
        assert vertices and all(min(v)>=0 and sum(v)==1 for v in vertices)
        for v in vertices:
            assert all(sum(a*b for a,b in zip(v,row))<=0 for row in planes)
        for _ in range(8):
            cost = [rng.randint(-10,10) for _ in range(n)]
            expected = min(sum(a*b for a,b in zip(v,cost)) for v in vertices)
            test = linprog(cost, A_ub=planes, b_ub=[0]*len(planes),
                           A_eq=[[1]*n],b_eq=[1],method="highs")
            assert test.success and abs(test.fun-float(expected))<1e-9
            count += 1
        assert not _clip_simplex(planes+[[F(1)]*n],n)
print(count,"independent LP minima match")

"""Explicit rational hand result for a two-cell depth profile."""
from os_photonics.thermal_residual import budget

# T=(1,2), L T=(1,1), power=(1,0), g=2. Test vector (1,3)
# gives mean rise 3.5, (L T).v / 2 per cell = 1, source=.125.
args = dict(n=2, conductance_W_K=2, power_W=[1]*4+[0]*4,
            rise_K=[1]*4+[2]*4, basis=[[1]]*4+[[3]]*4, eigenvalue=[2], reported_K=[3.75])
assert budget(**args) == [dict(source_K=.125, residual_K=.875, basis_K=2.5, reduction_K=.25)]
# Unit x-gradient on the first cell only, three neighbors and one bath.
args.update(power_W=[10, -2, -2, 0, -2, 0, 0, 0], rise_K=[1]+[0]*7)
assert budget(**args)[0]["residual_K"] == 0

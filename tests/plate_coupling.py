"""Independent rational marginal slice and proportional readings."""
from fractions import Fraction as F
from os_photonics.plate_coupling import vertices, compare
from os_photonics.common_plate import channel

args = dict(powers=[2,1], left_power=1, left_bounds=[[0,1],[0,1]])
assert vertices(**args) == [(0,1),(F(1,2),0)]
assert not vertices(**dict(args,left_power=4))
assert vertices(**dict(args,left_bounds=[[.25,.25],[0,1]])) == [(F(1,4),F(1,2))]

def air(v):
    return channel(wavelength_nm=500, angle_deg=0, polarization="s", substrate_n=1.,
                   indices=[], thickness_nm=[[]], electron_weights=[v])

r = compare(**args, pairs=[(air(2),air(.2)),(air(1),air(1))],
            thickness_nm=[1,2], panels=2, ceiling=.5)
assert r["opposite"].all() and not r["unresolved"].any()
assert (r["within_index"] == 0).all() and (r["above_index"] == 1).all()

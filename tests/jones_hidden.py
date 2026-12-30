"""Shared phase alone cannot distinguish signs on mirror branches."""
from os_photonics.jones_steps import force_sign

args = dict(source="synthetic force blind holdout", depth=16, force_values=[5, 0, -5, 0],
            force_errors=[0]*4, resolution_N=1)
torque = dict(quantity="torque_Nm", values=[0, 5, 0, -5], errors=[0]*4,
              observations=[[0, 4, 0]])
one = force_sign(**args, channels=[torque])
assert one["sign"] == 0 and one["opposite"]["status"] == "compatible"
for direction in (-1, 1):
    row = dict(torque, observations=[[0, 4, 0], [1, 3*direction, 0]])
    out = force_sign(**args, channels=[row])
    assert out["sign"] == direction and out["opposite"]["status"] == "incompatible"
    at_floor = force_sign(**dict(args, resolution_N=3), channels=[row])
    assert at_floor["sign"] == 0
    uncertain = force_sign(**dict(args, force_errors=[6]*4), channels=[row])
    assert uncertain["sign"] == 0
    bad = force_sign(**dict(args, force_values=[5, 1, -5, 0]), channels=[row])
    assert bad["status"] == "incompatible" and bad["sign"] is None
try:
    force_sign(**args, channels=[dict(torque, quantity="axial_N")])
except ValueError:
    pass
else:
    raise AssertionError("force leakage into withheld observations")

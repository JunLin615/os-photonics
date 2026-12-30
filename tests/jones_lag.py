"""A common shift must fit every second exposure."""
from os_photonics.jones_steps import solve

args = dict(source="synthetic opposite shifts", depth=16, step_tangent_radius=1)
a = dict(quantity="net_W", values=[10, 15, 10, 5], errors=[0]*4,
         observations=[[0, 15, 0], [1, 6, 0]])
b = dict(a, quantity="other_W", observations=[[0, 15, 0], [1, 14, 0]])
for row, expected in ((a, "1/2"), (b, "-1/2")):
    out = solve(**args, channels=[row])
    assert out["step_tangent"] == expected and out["sine"] == "1"
    assert solve(**args, channels=[row], lag_depth=0)["status"] == "unresolved"
    exact = dict(args, step_tangent_radius=0)
    assert solve(**exact, channels=[row])["status"] == "incompatible"
assert solve(**args, channels=[a, b])["status"] == "incompatible"
assert solve(**args, channels=[a, b], max_lag_boxes=1)["status"] == "unresolved"
try:
    solve(**dict(args, step_tangent_radius=-1), channels=[a])
except ValueError:
    pass
else:
    raise AssertionError("negative phase uncertainty")

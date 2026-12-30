from os_photonics.gain_guard import solve

frames = [dict(id=str(i), state=i, order=0, T=750000, C=250000, gain=[.8, 1.2],
               dark=dict(id="d"+str(i), T=0, C=0, duration_ratio=10)) for i in (0,1)]
model = dict(source="fixed", nominal_W=[1,1], residual_W=0, multipliers_W=[1,1], moments=[.5,.5])
case = dict(source="synthetic", kind="synthetic", risk=.01, frames=frames, model=model,
            independent_response=True, balanced_kernel=True, stationary=True, stable_dark=True,
            simultaneous=True, independent_poisson=True, unsaturated=True, outward=True,
            times_s={"0": 0, "1": 1}, gain_rate_per_s=.01)
ref = dict(id="pilot", frame_id="0", plus_share=[.5, .5], T=10**8, C=10**8,
           dark=dict(id="blocked", T=0, C=0, duration_ratio=4))
args = dict(measurement=case, standards=[ref], simultaneous_gain=True, independent_standards=True)
row = solve(**args)
assert row["status"] == "outer_only" and row["power_W"] == [1, 1]
assert row["science_risk"] <= .005 and row["risk"] == .01
assert solve(**dict(args, simultaneous_gain=False))["status"] == "unresolved"
assert solve(**dict(args, standards=[dict(ref, T=10**9)]))["status"] == "gain_mismatch"
try:
    solve(**dict(args, standards=[dict(ref, id="d1")]))
except ValueError:
    pass
else:
    raise AssertionError
assert solve(**dict(args, measurement=dict(case, stationary=False)))["status"] == "unresolved"

from os_photonics.gain_guard import select

assert select(model=model, frames=frames, count=1) == ["0"]
assert select(model=dict(model, multipliers_W=[1, "-3/2"]), frames=frames, count=1) == ["1"]

pilot = dict(ref, T=110000000)
fixed = solve(**dict(args, standards=[pilot]))
assert fixed["status"] in ("moment_mismatch", "gain_mismatch")
restored = solve(**dict(args, standards=[dict(pilot, gain_factor=[1.1, 1.1])]))
assert restored["status"] == "outer_only"
try:
    solve(**dict(args, standards=[dict(pilot, gain_factor=[0, 1])]))
except ValueError:
    pass
else:
    raise AssertionError

from os_photonics.gain_guard import timed

delayed = dict(measurement=case, standards=[pilot], reference_times_s={"pilot": 12},
               shared_drift=True, independent_standards=True)
assert timed(**delayed)["status"] == "outer_only"
assert timed(**dict(delayed, shared_drift=False))["status"] == "unresolved"
assert timed(**dict(delayed, reference_times_s={"pilot": 0}))["status"] == fixed["status"]
# Both pilots allow unity at the science times but disagree with each other.
other = dict(ref, id="second", frame_id="1", dark=dict(ref["dark"], id="off2"))
pair = dict(delayed, standards=[pilot, other], reference_times_s={"pilot": 12, "second": 12.1})
assert timed(**pair)["status"] == "gain_mismatch"
assert timed(**dict(pair, reference_times_s={"pilot": 12, "second": 23}))["status"] == "outer_only"
try:
    timed(**dict(pair, reference_times_s={"pilot": 12}))
except ValueError:
    pass
else:
    raise AssertionError

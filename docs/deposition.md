# Optical deposition history / 沉积光学监测

```python
from os_photonics import solve
case = solve({"task":"examples"})["deposition"]
for h in (2, 1, .5):
    r = solve(dict(case, quantum_nm=h, max_tick=int(500/h)))["result"]
    print(r["chi2"], r["path"][-1]["possible_ticks_nm"])
```

Offline inference from a stored record, without instrument control.
At time zero the new layer has zero thickness. At each positive time_s
it precedes the existing base.layers, viewed from the deposition side.
Use a [film](film.md) or [backside](backside.md) base and a known layer
material n. The material model is fixed during growth. The common
source, instrument, specimen and kind (synthetic or measured) apply
to every frame. Observations have unique ids, fit or holdout split,
quantity R or T, value, positive independent sigma and weighted
[samples](calibrate.md) at that time. Every frame must include fit data.
rate_nm_s limits the mean rate between successive frames. It is not a
penalty favoring any particular rate.

Search integer ticks from zero through max_tick, each quantum_nm thick.
Accumulate squared standardized residuals. A sliding minimum computes
the cheapest feasible predecessor for every tick. A reversed pass computes
the cost of the best continuation. Retain a tick if the sum is within
delta_chi2 of the best complete path. possible_ticks_nm lists consecutive
runs of **grid points**. Arbitrary combinations across frames may be
incompatible. final_stack uses a single best path. Holdout readings
only score this path. A tie is not resolved by the validation data.

No temporal drift, uncertainty in optical constants or correlated errors
are included. Use the calibrated rates and instrument model appropriate
to the specimen. no_grid_path may indicate an inadequate grid. Repeat with
a smaller step and larger maximum thickness before interpreting ambiguity.

合成见证片的折射率为 2，监测波长 600 nm，入射和出射均为空气。
仅保留最后一帧时，1 nm 格点给出 146–154、296–304、446–454 nm
三组解。联合四帧和 0.4–1.6 nm/s 的速率范围后，终点只保留
296–304 nm；步长减半后为 295.5–304.5 nm。400 nm 留出读数不参与选解。
这些离散集合不是连续置信区间，也不能自动转用于另一块样品。

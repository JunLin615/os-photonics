# Sequential deposition inference / 多层沉积历程联合反演

```python
from copy import deepcopy
from os_photonics import solve
full = solve({"task":"examples"})["growth"]
single = deepcopy(full)
del single["stages"][1]["frames"][0]["observations"][1]
for request in (single, full):
    r = solve(request)["result"]
    print(r["retained"], r["predictions"], r["histories"][-1]["holdout_chi2"])
```

Use the [deposition](deposition.md) base, provenance, delta_chi2 and
instrument conventions. Specify 2–10 stages in growth order. Each supplies
layer, quantum_nm, max_tick, rate_nm_s and frames. Time starts at zero
for each new layer and final thickness is fixed at its last frame.
Every new layer is deposited on top of all earlier layers. final_stack
therefore reverses growth order. All observations and optional probes
have distinct ids. A probe specifies quantity R or T and weighted samples
on this same finished specimen. No device control is involved.

The single-layer dynamic program gives the minimum sum of squared
standardized fit residuals at **each reachable terminal tick**.
Keep every prefix, including poor local fits, because later measurements
can alter the ranking. Earlier internal histories affect later data only
through the completed stack. counts tracks reachable endpoint tuples.
retained contains the joint tuples within delta_chi2 of the global minimum,
with a 1e−10 (1 + best cost) comparison allowance. Multiply ticks by the
corresponding stage quantum_nm. predictions gives ranges and endpoint
witnesses over those same tuples. Do not mix marginal extrema.
histories traces one minimizing tuple. Its possible_ticks_nm is conditional
on that stage's selected endpoint and earlier layers. Holdouts only score
the selected path. Ties are sensitive to roundoff. Use the full retained
set to assess ambiguity.

This is an exhaustive discrete profile with independent residuals and
known indices and rates within supplied bounds. The grid may miss solutions.
Repeat on refined grids before drawing conclusions. Work grows with the
product of reachable endpoints. Requests exceeding 20,000 tuples at a
stage or a million estimated observation/grid work units fail explicitly.
There is no silent pruning. [Tests](../tests/growth.cjs) independently
enumerate internal paths and perturb validation data.

合成双层膜在空气中，格点步长 5 nm。仅用 600 nm 监测时，
沉积顺序下 (75,50) 与 (225,50) nm 同时保留。首层增加半波光学厚度
不改变该波长功率。532 nm 正入射成品透射率却分别为 0.807312 和
0.908962。第二层加入 500 nm 监测后，仅余 (225,50) nm。
450 nm 留出反射率为 0.0941575，未参与选解。该离散结论未涵盖材料漂移、
相关误差、见证片与产品差异或连续厚度偏差。

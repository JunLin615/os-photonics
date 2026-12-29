# Thermo-optical equilibria / 光热平衡分支

```python
from os_photonics import solve
q = solve({"task":"examples"})["thermalloop"]
print(solve(q)["result"]["equilibria"])
```

Each film layer supplies [n,k], dn_dK, dk_dK, expansion_per_K and thickness_nm
at reference_K. Index and thickness change linearly over valid_K. The incident
and exit media are fixed. Only absorption inside the layers heats one
isothermal node. With incident power P, conductance G and heat capacity C,
C dT/dt = F(T) = P A(T) − G(T − bath_K). Two uniform grids of intervals
and twice intervals locate exact zeros and sign brackets for bisection.
Compare coarse_K with equilibria and inspect scan. Even agreement can miss
tangencies and close pairs. A residual or boundary root has no slope test.
For interior roots, two central differences estimate F′ and its change.
Absolute slope within margin_W_K plus that change is marginal. Negative
slope gives local decay, positive gives growth, with time C/|F′|. The gain
1 + F′/G concerns numerical fixed-point iteration only.

合成例用 532 nm 正入射、厚 1 mm 的强吸收层，令 x 为相对 300 K 的温升，
k=4−0.2x，n=1。用不透明极限的菲涅耳吸收率 1/[1+(2−0.1x)²]
可独立复算。19.2 mW 入射、1 mW/K 散热、1 mJ/K 热容下，平衡温度
307.473、313.511、319.016 K，依次稳定、不稳定、稳定。
单值材料也可能有历史依赖。与 [温度扫描](../benchmarks/thermal_scan.py)
中的指令滞后和人为材料分支需分别检验。不能据此判定真实材料本征滞回。

Run `node tests/thermalloop.cjs` for the analytic roots and a stable root
with divergent fixed-point iteration. With os-physics at
`c02eef56d1c519d8b876d8063dbd834e85165fa2` also installed, run
`python examples/branch_history.py`. An independent opaque-limit law
predicts midpoint powers. Physics replays these constant interval powers
and checks every sample against exponential cooling. Compare 90 s traces
from 313.3 and 313.8 K as the step falls from 0.5 to 0.125 s. This tests
branch selection and heat integration for this synthetic node only.

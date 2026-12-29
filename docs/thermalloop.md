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

## Turning powers / 转折功率与漏根

For A > 1e−10 and T ≥ bath_K, parametrize P(T)=G(T−bath_K)/A(T).
Local three-sample extrema on both grids seed ternary searches assuming
one extremum per bracket. Compare folds with coarse_folds. Near equality
(relative 1e−10) flags near_folds and prevents a sampled pass. This numerical
guard cannot bound material or discretization errors. A refined extremum
with the target power strictly between it and both endpoints warns of
missed_pairs if fewer than two crossings were found there. Candidates do
not add unverified roots. Noise, flat extrema, invalid subintervals and
unresolved oscillations can defeat the search.

在上述不透明极限，所需毫瓦数为 x[1+(2−0.1x)²]，求导得转折点
310 K、20 mW 与 316.666667 K、18.518519 mW。将示例改成
`solve(dict(q, power_W=.01853, intervals=4))`，两级符号扫描都只检出一个根，
转折检查仍会给出 grid_sensitive。改为 256 区间可检出三个根。20 mW
时切点需要另行分析。示例有效域止于 319.9 K，不能向上外推跳变后的温度。

## Constant-power hold / 恒功率驻留

```python
q.update(power_W=.01999)
low = solve(q)["result"]["equilibria"][0]
q["hold"] = dict(initial_K=low["temperature_K"]-.01,
                 duration_s=5, steps=80, atol_K=1e-5)
t = solve(q)["result"]["transient"]
print(t["history"][-1], t["change_K"], t["residual_J"])
```

An exponential half-step predicts absorption, frozen over a full exponential
step from the original temperature. Compare steps and twice steps at common
times. History contains the finer trajectory with instantaneous R,T,A.
Midpoint quadrature estimates heat input and loss to the bath independently
of stored heat. Both the maximum temperature change and |residual_J|/C must
fit atol_K for sampled status. Repeat refinement for fast transitions.
Invalid predictor or endpoint temperatures abort the request.

合成例在 19.99 mW 低温稳定点附近，线性弛豫时间约 31.65 s。
初始低 10 mK，经过 5 倍裸热时间常数 C/G 后仍低约 8.52 mK。
测试通过分离变量，独立对 C/F(T) 从初温到末温积分以核对耗时。
[扫描基准](../benchmarks/thermal_scan.py) 的 5τ 驻留结论依赖其单向热模型。

### Tabulated thermal response / 温度切片与单侧稳定性

Alternatively use [thermal_index planes](thermo.md) instead of n,
dn_dK and dk_dK. Insert every interior knot (knotRows) into both
root scans. Keep scan, folds and coarse_folds on the original uniform
grids. A fold search on those grids may miss a sharp corner. Exact
zero tests can also miss contacts with small floating residuals.
At a knot root, compare one-sided slopes ordered below and above,
each with its coarser estimate. Opposite signs give one_sided and an
unresolved overall status. Report no single linear time constant.
Away from knots limit the slope step by distance to the nearest knot.

运行 `node tests/thermalloop.cjs`。合成不透明层 n=1，300–310 K
取 k=2，310–314 K 线性降到 0.6。热浴 300 K，热导 1 mW/K，
入射 20 mW。310 K 处吸收一半，净热流为零。由 A=4/(4+k²)
得两侧净热流斜率分别为 −1 和 +0.75 mW/K。下侧扰动恢复，
上侧扰动偏离。只看中心差分会误判为稳定。这个分段模型的尖角
可能来自插值，不能直接解释为材料相变。

### Shared temperature across lines / 多谱线共享同一温度

Use lines instead of stack.wavelength_nm. Supply 1–32 increasing
[vacuum nm, positive incident power fraction] pairs summing to one.
Power fractions stay fixed as total power varies. The lines are
incoherent at the thermal time scale and share a footprint, angle
and polarization. Evaluate each film at the same instantaneous
temperature before adding absorbed watts. Each scan and history row
retains per-line rates. Conventional layer n,k and slopes are common
to all lines. Use thermal_index to model dispersion.

安装后运行 `python -m os_photonics < examples/thermal_lines.json`。
不透明层 532 与 633 nm 的 k 在 310 K 都是 2，但斜率分别为
−0.35 与 +0.35 K⁻¹。保持 20 mW 总入射，任意比例在 310 K 都
吸收 10 mW。用 A=4/(4+k²) 独立微分，等分时净热流斜率
−1 mW/K，只留 532 nm 时变成 +0.75 mW/K，只留 633 nm 时
为 −2.75 mW/K。相同的静态温升不能确定扰动后是否恢复。

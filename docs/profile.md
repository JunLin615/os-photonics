# Search competing coating thicknesses / 膜厚多解

```python
from os_photonics import solve
request = solve({"task":"examples"})["profile"]
request["bounds_nm"] = [109,356]
result = solve(request)["result"]
print(result["minima"], result["diagnostics"], result["predictions"])
```

Choose one zero-based layer, bounded thickness range and a list of {id,n} material hypotheses. The hypothesis replaces this layer's material label and index. Include only process-compatible hypotheses. All other layers stay fixed. Supply [calibration](calibrate.md) observations, optional split correlations, delta_chi2 and optional probes. Fit rows alone determine the search. Each material receives an even number of intervals and an independent half-count comparison. Adjacent grid samples bracket local minima, refined by golden-section search down to tolerance_nm. Endpoints can win. Index fields refer to the minima array. Reported ranges span retained local solutions only. They do not represent continuous confidence regions.

In the synthetic Airy example, 600 nm alone admits 150 and 300 nm film thicknesses. The candidate reflectances at 400 nm differ by 0.36. A flat grid reports both endpoints and a flag. For changed counts, large shifts, broad flat regions or unresolved fine fringes, refine and offset the search grid. Even agreeing scans can alias the same narrow resonance. The method assumes a single local minimum per bracket. Use prior material and metrology evidence to determine the admissible range.

对指定层、每种允许材料分别进行一维有界搜索。先用拟合观测定位局部极小值，再用留出观测独立打分。合成单层膜在 600 nm 下有 150、300 nm 两种厚度解，400 nm 的反射率相差 0.36。输出的厚度区间只覆盖保留的局部解，不是连续置信区间。粗细网格可能同时漏掉窄极小值，应检查解的个数与位移，必要时平移并加密搜索网格。

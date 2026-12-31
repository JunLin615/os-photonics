# Polygonal part qualification / 任意多边形全片验收

Install Shapely 2 with the [batch design tools](design.md). Run outside the checkout.

```sh
python -BI -m os_photonics.workflow --example contour_yield | python -BI -m os_photonics.workflow
```

Use `workflow.example("contour_yield")` for the editable two-step input.
The first step selects a shared recipe. The second calls `film_yield.solve`.
Withhold `blind_csv` and set `rounds=[]` before buying a reading. Save
`registration` and pass it back as `expected_registration` on replay.
Append one raw CSV per selected quote to rounds. Holdouts never update the plan.

* Optional `contour_mm` contains one simple exterior ring followed by hole rings,
  each a list of planar [x,y] vertices in plate mm, entirely inside the grid.
  Every tile has a coverage bit and every bin a relative irradiance in the
  original x-fastest order, including empty tiles. Each clipped area is
  multiplied by its irradiance and normalized over the entire part for that
  bin. Each receiver bin's incident W refers to the whole part. Supply
  `density_by_bin` keyed by bin ID or a common `density`. Missing areas
  retain passive 0 to incident power times maximum responsivity bounds.
* Optional `joint` rules combine receiver currents in A with signed dimensionless
  coefficients and inclusive `limits_A`. Evaluate all limits on the same
  process subcell before deciding. Different subcells can fail different
  limits. Rectangular hulls of clipped tiles, independent interval arithmetic
  within a subcell and floating point polygon operations can loosen results.
* `conditional=true` minimizes the worst remaining weight of opposite
  definite decisions over at most `horizon` future purchases within budget.
  Tie breaks favor lower immediate worst loss, price and then quote ID.
  For each quote, expand each predicted interval by its quoted halfwidth.
  Sweep closed intervals for maximal overlapping groups. Every other outcome
  retains a subset, which cannot increase optimal loss. Branch centers
  are representative endpoints in quote units. Future intervals are held
  fixed in lookahead. Actual CSV replay refits shared gain, reports overruns
  and plans again with a fresh horizon. Search can grow exponentially.
  Zero conflict weight permits unresolved parts. No probability law is inferred.

安装 Shapely 2 后从仓外运行。第一步选共用配方，第二步按逐件电流判定。
可选 contour_mm 首环为外边界，余环为孔，单位 mm，须完全落入网格。
每个谱角箱以格内常照度乘裁切面积，按全片归一。横向先变，空格保留原编号。
缺面按无源上下界，缺件另计。joint 用无量纲正负系数组合安培读数，
同一工艺子区间须满足所有指标。轮廓外包、层间相关放宽和浮点运算限制精度。

补采前留空 rounds 并移除 blind_csv，保存 registration，回填到
expected_registration，按选择顺序追加每轮原始 CSV。条件策略在预算与给定步数内
最小化最坏剩余明确相反判定的加权盒对数。闭区间端点保留重合情形，预演只筛盒，
实际补采后重估共用增益、标记误差超支并重新选购。搜索成本随步数可指数增长。
零分歧仍可能未决。此处为合成算例，未估计统计良率。

Synthetic check / 合成核验。A 的差分电流约 241.65–260.55 µA，
B 的反射电流超过 223 µA，C 缺 0.064 mm²，另缺一件。
See tests/film_contour.py for independent midpoint Fresnel integration and
a branching case resolving all conflicts when every fixed pair misses one.

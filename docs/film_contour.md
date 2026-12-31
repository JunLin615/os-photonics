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

## Curved parts and gain updates / 曲边连续照度和增益更新

Run the synthetic two-lot example with standard Python and Node after installation.

```sh
python -BI -m os_photonics.workflow --example wafer | python -BI -m os_photonics.workflow
```

* Instead of contour_mm use `ellipses_mm=[[cx,cy,rx,ry],...]`. The first
  axis-aligned ellipse bounds the part, later ones remove holes. All lengths
  are mm in the plate frame. Require disjoint hole boxes and normalized
  center distance plus largest normalized semiaxis below one. This sufficient
  test may reject valid geometries. The optical model bounds thickness over
  full intersecting tiles. Refine tile spacing independently of process cells.
* Use `nodes_by_bin` with one nonnegative relative irradiance per grid
  vertex, x fastest. The continuous bilinear interpolant uses the moments
  of 1, u, v and uv in local unit-square coordinates. Integrate between
  chords and circular arcs in scaled coordinates or use signed polygon
  triangles (Shapely for polygon clipping only). Inspect fractions and
  uncovered_W. Incident W is normalized on the part after removing holes.
  Floating cancellation on thin slivers can affect small weights.
* `ratios` maps names to numerator and denominator current IDs (including
  joint currents) and dimensionless inclusive limits. Form interval quotients
  before pooling process subcells. A possible nonpositive denominator gives
  a null prediction and unresolved ratio. Separate numerator and denominator
  ranges can overestimate variation. All rules apply together.
* Set conditional and positive integer `reading_cells` to preview gain
  updates. Divide the possible center range into that many closed equal
  bins. Expand each by the quote halfwidth, intersect each box's shared
  gain with that observation, then recompute future probe ranges. R and T
  use dark-corrected fractions, thickness uses nm and leaves gain fixed.
  This bounds worst residual conflict on the binned policy. A coarse bin can
  hide a useful purchase. Replay the actual readings to decide each step.
  Cost grows exponentially in the horizon. See tests/film_wafer.py for the
  separate calibration-only first acquisition and independent polar integral.
  The wafer example itself purchases two thickness readings.

仓外运行上述合成例。ellipses_mm 依次为轴对齐外椭圆和孔，各行为中心及半轴，
单位 mm。孔外接框须分离，归一化中心距加最大归一化半轴须小于一。
nodes_by_bin 按 x 先变列出非负格点照度，在片内按双线性函数的四个矩积分，
扣孔后逐谱角箱归一。曲边处膜厚按整格外包，窄条浮点消减需独立检查。
ratios 在同一工艺子区间内用两路电流或线性组合之比与无量纲限值比较，
分母可能非正则未决。合成 A 差分与泵浦之比约 1.112–1.263，B 泵浦超限，
C 信号约 725 µW 未覆盖，另缺一件。无量产统计含义。

启用条件策略和 reading_cells 后，对可能读数中心等分闭区间，再按报价半宽扩张。
逐盒更新共用增益后重算后续探头，反透用扣暗参考比，膜厚不改增益。
分箱可能遮蔽可行方案，按实际原文回填重选。主例买两次膜厚，另测首轮仅收紧
增益、次轮才区分相反结论。盲测仍不参与拟合或决策。

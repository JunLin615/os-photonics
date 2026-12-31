# From deposition records to system limits / 沉积记录到整机判定

Install with NumPy and SciPy and run `python -I tests/film_screen.py`.
This complete synthetic Python, JSON CLI and study replay uses a unit analyzer,
an index-two quarter-wave witness (0.64 W transmitted for 1 W input), a
half-wave product with a thickness interval, and a separate signal test.
See [tensor layers](film_tensor.md) and [workflow](workflow.md).

安装后按上方命令复算。合成单位响应检偏器、四分之一波见证片和半波成品
经独立信号门限筛选。测试含整份 JSON、命令行和归档复算。并无实测验收。

* film_screen.records reads authorized local CSV text. Map id, split, setup,
  current and tolerance to distinct headers. Supply delimiter, unit (A, mA,
  uA or nA), source and kind (measured or synthetic). A blank current stays
  missing. Preserve original records separately. Study archives include inputs.
* film_screen.screen accepts these observations, film_instrument.calibrate
  output, discrete shared candidates as for film_tensor.transfer and a setups
  map to incoherent current_range states (air ports, continuous boxes allowed).
  requirements maps any system setup names to inclusive [min,max] in A.
  Use distinct observation IDs across fit, witness and product. The caller
  must ensure separate acquisitions and matching instrument conditions.
* Each candidate is evaluated once per needed setup. Only a disjoint witness
  excludes it. Missing or overlapping witnesses remain possible. At least one
  fully retained candidate is required for a decision. Blind product mismatch
  blocks acceptance without refitting. Pass requires all remaining products
  and requirements inside. Fail requires validated products and every remaining
  candidate definitely failing some requirement, potentially different ones.
  An overlap alone cannot establish feasibility.
* Optional nonnegative sigma_margin expands predictions by that multiple of
  the calibration standard deviation upper estimate for comparisons only.
  Returned hulls exclude this margin and are null on incomplete prediction.
  This is a deterministic screening rule without statistical coverage or
  outward floating point rounding. It does not infer unlisted processes.

本地 CSV 按表头映射，容差为同单位绝对值，空读数保留。请自行确认许可、
独立采集和工况一致，归档会含输入。见证片仅在预测与实测区间不相交时
排除该工艺。部分重叠或缺测仍参与整机包络，至少一个完全保留才作结论。
成品留出失败单列且禁止通过，不回拟。整机通过要求所有余下候选的成品与
各要求均落在区间内，失败要求成品通过且每个候选都有明确超限项。其余
保留未决或未验证。标定标准差上估的倍数只扩展比较区间，未计入输出
电流包络。无统计覆盖承诺，未外向舍入，不能推断未列工艺。

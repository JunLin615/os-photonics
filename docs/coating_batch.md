# From witness to receiver / 从见证片到接收机

Run the synthetic example after installation. 安装后直接运行内置合成示例。

```python
from os_photonics import solve

job = solve({"task":"guide", "model":"coating_batch"})["example"]
report = solve(job)["result"]
print(report["status"], report["ranges"])
for row in report["products"]:
    print(row["id"], row["fit"], row["holdout"], row["failed"])
    # Reuse the actual product at another wavelength / 复用成品模型
    print(solve(dict(row["model"], wavelength_nm=500, angle_deg=15,
                     polarization="p"))["result"]["R"])
```

```sh
echo '{"task":"guide","model":"coating_batch"}' | python -I -m os_photonics |
python -c 'import json,sys;print(json.dumps(json.load(sys.stdin)["example"]))' |
python -I -m os_photonics
```

The 350 nm process ceiling rules out H450. A 600 nm glass witness fits
both H150 and H300. The independent 400 nm product check favors H150.
Only H150 blocks enough pump and only H300 passes enough signal.
The joint answer is `none_pass`, even though each marginal range includes
a passing value. These illustrative thresholds have no hardware significance.

工艺厚度上限 350 nm 排除 H450。600 nm 玻璃见证片对 H150 与 H300 无法区分，
400 nm 成品留出数据支持 H150。只有 H150 抑制泵浦达标，只有 H300 信号透过达标，
所以没有同时合格的候选。阈值仅作合成演示。

## Supply your run / 替换输入

- Name the data and illumination in `source`. Use named `candidates` with unique
  `id` and product `stack` as in design. Put [calibrate](calibrate.md) fields
  except candidates in `calibration`. Its process filter and fit Δχ² alone
  control membership. A fully rejected process set is an input error.
  Specimen mappings affect observations only. Use independent holdout data.
- Give each band a distinct `id`, `quantity` R or T and inclusive fraction
  `min`, `max` or both. Each mutually incoherent ray specifies incident
  `power_W`, vacuum `wavelength_nm`, `angle_deg` from the front normal
  and local `polarization` s, p or unpolarized (equal powers).
  Transmission enters the substrate for film. With `substrate_thickness_nm`
  it exits the rear of the plate via backside, requiring round-trip
  `coherence` on the stack or each ray. Supply that field again on replay
  if only rays provided it. No phase between rays or downstream collection
  efficiency is inferred.
- Explicitly book any unsampled incident watts in `uncovered_W` (default 0).
  `known_R_W` and `known_T_W` exclude them. The requested `power_W` bounds
  add zero to all missing watts, then divide by total incident power for
  `fraction`. A band passes if contained, fails if disjoint and otherwise
  remains unresolved. Supply positive total power. Invalid samples error.
  Floating-point limits need engineering margins.

用 `source` 记录来源。每个候选提供唯一编号与成品膜系，`calibration` 沿用
[校准输入](calibrate.md)（候选除外）。仅按工艺约束及拟合 Δχ² 保留，
全部工艺不符时报错。见证片映射只用于观测，留出数据应独立。
各波段按编号给 R 或 T 比例闭区间，可单侧。每条互不相干的光线给入射瓦数、
真空波长（nm）、相对前表面法线角（度）与局部 s、p 或等权未偏振。
半无限基底计算进入基底的功率，有限厚度计算背面出射功率，后者须在膜系或光线
给往返相干度。未建模入射瓦数须显式计入 `uncovered_W`，默认零，按零至全额
传播并用总入射功率归一化。总功率须正。非法采样报错。没有光线间相位或后级收集模型。
边界比较需预留浮点裕量。

## Read the result / 读取判定

Check `calibration.scores` and `rejected` by zero-based index in
`candidate_ids`. Optional `max_fit_chi2` and `max_holdout_chi2` grade
scores separately. Missing data and omitted limits yield `missing` and
`ungraded`, respectively. A product fails on any failed band and passes
only if all pass. Overall `all_pass`, `none_pass`, `mixed` or `unresolved`
describes predicted performance among retained products only. Any unresolved
product makes the aggregate unresolved. Inspect the three id lists and
individual grades before using a model. Marginal `ranges` name endpoint
products and cannot be combined into a fictitious stack.

按从零起的候选索引查校准分数与淘汰记录。可分别指定拟合及留出 χ² 上限，
缺数据或缺限值分开标记。任一波段失败即为该候选失败，全部通过才通过，
其余未决。总结果只描述保留集的预测性能，有未决候选即未决。
选用模型前另查拟合及留出等级。各波段端点可能来自不同膜系，不能拼接。
有限候选不代表置信区间或出厂认证。

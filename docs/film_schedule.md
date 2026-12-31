# Scheduling spectral scans / 多轴工艺与分时补采

Use the [curved wafer](film_drift.md) CSV registration. After a normal
installation with Node on PATH, run in a fresh directory.

```sh
python -BI -m os_photonics.workflow --example scheduled_wafer > study.json
python -BI -m os_photonics.workflow < study.json > forecast.json
```

In Python use `workflow.solve(**workflow.example("scheduled_wafer"))`
or supply resolved plans directly to `film_yield.solve`. The full example
evaluates 128 joint cells and can take several minutes. For a quick
interface check set every divisions count to one. A wider outer cover
can obscure opposing decisions and remove the incentive to buy anything.

* Replace a lot's single axis with ordered `axes` and `shape`.
  Each normalized coordinate in [0,1] has as many Bernstein controls as
  its shape entry. Flatten the tensor of material maps into fields with
  the last index varying fastest. Matching axis names across lots mean
  the same coordinate. The example shares one scale coordinate and has
  separate radial profiles. Restrict each dimension before taking the
  convex hull. Extra 16-way refinement operates on the first axis only.
  Per-layer bounds lose correlation within a cell.
* For optical readings use drift.surface.range_nm and a rectangular
  drift.surface.blend of coefficients in [0,1]. Evaluate the tensor
  Bernstein polynomial B with rows in normalized time and columns in
  normalized nominal wavelength (midpoint of the registered setting).
  Gain after slit averaging equals (1−B)g0 + B g1. The two unknown
  anchors have priors gain and drift.end_gain. They need not occur at
  either time endpoint. The surface shape is prescribed. Every batch,
  hypothetical bin and held optical row uses the same two anchors.
  Thickness and current are direct readings. No intra-slit variation
  of electronic gain or extrapolation of settings is modeled.
* With conditional planning and reading_cells, schedule.start_s and
  deadline_s define a single instrument window. Each candidate reserves
  [time_s − duration_s, time_s], with calibration at completion. Adjacent
  slots may touch. Include setup in duration. The minimax search enforces
  nonoverlap and budget at every branch. It breaks equal worst residuals
  by immediate worst residual, immediate cost and ID. Only the first
  purchase is committed on supplying its raw CSV in rounds. Rerun after
  each acquisition. Keep training available before the first slot.

Save inputs, provenance, revision, actual rounds and the resulting
prediction_sha256 **before opening** independent blind_csv for the
registered lot and part. Supply that digest as expected_prediction.
Scheduled runs require this even for synthetic scores. joint_holdout
checks whether all held rows could share one calibration in each frozen
box. Exclusion rejects that box under the model. Non-exclusion is
inconclusive because of interval relaxation and floating arithmetic.
This diagnostic never changes training, purchases or count bounds.
A digest cannot certify prior blindness, rights or sample identity.

合成例有两个独立径向轴和一个跨批公用尺度轴。各批 axes 的顺序与 shape
一致，fields 按末轴最快展开，逐轴限制后包络。加密仅细分首轴，格内
逐层相关会放宽。时谱增益用已知 Bernstein 曲面的行表示归一时间，列表示
标称谱窗中点，读数完成时按曲面值在两个未知公共增益之间插值，作用于
狭缝平均之后。厚度和电流直读。固定预约用秒，包含准备时间，允许首尾相接。
逐支满足预算与截止时刻，每次回填一份真实取得的补采 CSV 后重新规划。
分歧权重依赖网格，不能当作良率。先保存同件登记、来源许可、版本、
补采和预测摘要，再开启独立留出。联合留出仅检验共同标定是否被排除，
不回训、不改变合格数。示例没有新增实测。

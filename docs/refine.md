# Thickness refinement / 膜厚细化

Use the [design](design.md) targets, allowed_materials and scenarios
with one stack. Use R, T or total finite-layer absorption A. Each layer varies independently. For transparent propagating R or T the compiled reflection
recursion differentiates (r+z)/(1+rz) with respect to its complex
round-trip return z. A reverse pass accumulates all dR/dd in linear
time. Use T = 1−R. The ordinary film solver checks the objective at
the initial and returned thicknesses.

For weighted margins m the line search improves
−τ log Σ exp(−m/τ), τ = smoothing. Worst-case targets contribute
individual terms, mean targets one term per scenario. The reported
solution has the best actual minimum margin visited. Repeated worst
samples can affect the smoothed trajectory. Start with feasible
thickness bounds in nm for every scenario. step_nm limits the largest
component of each step. max_evaluations includes the initial state.
Neither stalling nor budget exhaustion establishes optimality.

Optional quantum_nm gives a second candidate rounded to a common
zero-based tick grid and constrained by every scenario. Inspect
quantized.training separately. The nearest ticks need not maximize
the margin or even pass. Holdout targets never enter search.

```sh
python examples/recipe_challenge.py
python examples/detector_redesign.py
```

合成二向色镜在短波偏重的探测条件下，16 层原方案低于 70% 目标。
另一轮搜索从 32 层、490 nm 中心参数出发，使用相同 H/L 色散表，
每层 50–110 nm，厚度步距 0.25 nm，独立调整各层。训练时对 532 nm
取 40°、45°、50° 下两偏振的最大泄漏，对信号取 45° 下每 10 nm 的
等入射偏振探测权重，另查 ±1% 共同沉积偏差。首层 50.50 nm 在薄档
会低于 50 nm，量化应至少取 50.75 nm。返回候选须重新评估。

脚本对量化结果用连续角度和共同厚度范围复核激发光，再用分段积分核对
三档厚度下的 550–900 nm 探测率。增加膜层数改变了设计空间，不能据此
断言 16 层无解。未验证信号的连续膜厚包络、入射角扩展、独立随机层差、
背面反射、吸收、机械应力或实际工艺。全部为合成算例。


## Wider illumination / 扩大角度范围

Optional memory from 1 to 32 selects a limited-memory BFGS direction
with projected steps and the existing acceptance test. The default
zero retains gradient steps. Curvature pairs with insufficient positive
curvature are discarded. Projection and normalized steps make this a
local heuristic. No global optimality or convergence rate is claimed.

Run `python examples/multiangle.py`. Adding the 40° thick-condition
test challenges the previous 45° design. A new local search starts
with 18 pairs and trains on separate 40°, 45°, 50° signal objectives.
The script also reruns a frozen tick vector from this search independently
of platform-specific optimization decisions. At the 40° thick condition,
a bare back gives a relative detected signal of about 0.681–0.699,
while the hypothetical n=1.25 rear film gives 0.707–0.727. The bare
plate fails the 70% example threshold. Receiver curves and substrate
coherence are unchanged. The rear material requires separate process
qualification.

在 32 层设计中，45° 的结论不能推广到 40°。脚本分别输出本次优化和
固定 36 层配方的复核结果。固定配方检查了两种背面处理的激发光上限，
前后膜同比例变化。信号按前膜共同增厚 1% 且后膜标称厚度计算，另查
未进入训练的 42.5°、47.5°。未对信号角度连续包络作保证。增加层数
和背面材料都会提高制造要求，候选均为合成数据。

## Absorbing layers and internal evanescence / 吸收与倏逝场

The complex path propagates reflected and transmitted amplitudes together.
For interface reflection a, one-way layer phase p, and downstream amplitudes
r,t, write z=p²r, D=1+az. The new amplitudes are (a+z)/D and (1+a)pt/D.
Differentiate p using i k_z p, retain the local complex derivatives, then
carry two adjoints from the incident side. For a power |u|² use 2 conjugate(u)
and take the real part after the chain rule. Transmission includes the
admittance ratio. For finite layers differentiate the integrated electric
dissipation from [film](film.md) directly. For unit incident field
at the current interface, let u be the forward entrance factor,
p the one-way propagation factor and r the downstream reflection.
The loss recursion is |u|² times the sum of the layer integral
with incident fields (1,p r) and |p|² times downstream loss.
Carry the adjoints of downstream reflection and real loss, including
the variation of u and both layer entrance fields. Divide by the
external incident admittance once. Even transparent spacers can
alter heating of adjacent layers. This avoids computing A and
its derivatives by subtracting nearly equal outgoing powers. No division by the total reflection
or transmission is necessary. Exact cutoff remains unsupported.

See `node tests/lossslope.cjs` and `python tests/smoke.py`. Starting with
120 nm of the synthetic [fitted material](oscfit.md) and 70 nm of n=1.3 on
n=1.5, target mean T≥0.8 and maximum A≤0.06 at 532 and 570 nm, 42° p,
nominal and +1% common thickness. A 0.25 nm grid gives 80 and 72.75 nm.
Worst training A is 0.05939. The 620 nm holdout gives A≈0.12945. These
are different spectral conditions. Use separate validation wavelengths
before accepting any design. These tests do not vary the fitted material.

复数递推同时求反射和透射，对每层膜厚的导数通过反向传播一次计算。
优化用功率差求总吸收，复核用各层通量损耗相加。上述合成算例在两个训练
波长通过，但在 620 nm 留出波长吸收超限，不能认定为宽带合格。

## Optimize both faces / 双面优化

```python
from os_photonics import solve
layer = dict(n=1.5**.5, thickness_nm=70, bounds_nm=[45, 135])
plate = dict(layers=[layer], back_layers=[layer], substrate_n=1.5,
             substrate_thickness_nm=1e6, coherence=0)
point = dict(angle_deg=0, wavelength_nm=532, polarization="p", weight=1)
target = dict(id="signal", direction="max", quantity="T", weight=1,
              limit=.999, reduction="mean", samples=[point])
both = solve(dict(task="refine", stack=plate, source="synthetic",
                  targets=[target], quantum_nm=.25))["result"]
assert both["quantized"]["ticks"] == [434, 434]
assert both["quantized"]["training"]["meets_limits"]
```

For this transparent matched quarter-wave pair the predicted 108.5 nm
per side is the nearest 0.25 nm tick to 532/(4√1.5) nm. T≈0.99999985.
Use [design](design.md) ordering for constraints and scenarios. Hold
a coating thickness fixed by using equal bounds (choose an exact tick
when quantizing). The substrate does not enter the thickness vector.

Differentiate the complex amplitudes of the forward and reversed front
coating and the rear coating. At fixed substrate phase the feedback
coefficient is g. With coherence μ the mean return multiplier is
M=μ/(1−μg) and its mean squared modulus is
K=(μ²+(1−μ²)/(1−|g|²))/|1−μg|², using K=1/|1−g|² at μ=1.
Keep the cross term in reflected power and use K for the returned
intensity. Re-evaluate with backside, which sums individual absorption
terms. Run `node tests/plateslope.cjs` to compare s,p derivatives
of R,T,A at μ=0,0.4,1 in a lossy two-sided stack.

合成算例两面分别收敛到四分之一波厚度附近。梯度计算区分往返振幅均值
和强度均值，并对前膜双方向及后膜求导。基板厚度、吸收和入射条件固定。
目标样本不能保证区间内的最差表现，需额外核对谱宽、角度和制造偏差。

## Independent layer error exchange / 独立层厚偏差

Run [error_exchange.py](../examples/error_exchange.py). Optional exchange
accepts layer_radius_nm in front then rear order, rounds (1–10, default 3)
and corner_audit (default false). Each named scenario and the nominal
condition gets independent additive offsets after the scale and bias.
Both all-positive and all-negative extremes enter the search from the
start so layer thicknesses stay feasible throughout the box.

After each local search and optional tick rounding, differentiate each
weighted mean or each worst-case sample. Propose offsets in the direction
reducing the margin and re-evaluate the full objectives. Append the worst
new pattern if it reduces the active score, then restart from this design.
History distinguishes local termination from exchange stopping. Stopping
does not prove there is no worse corner. The optional budgeted audit adds
all sign patterns after training. It cannot exclude interior extrema.

In exchange mode, stack is the selected design (quantized when requested).
scores[0] is the starting recipe. Later indices identify successive designs
evaluated on the same final scenarios. Only those designs enter selection.
search_scenarios excludes extra audit cases. Holdout data is scored only
after selecting the design. Synthetic four-layer corner scores increase from
0.14765 to 0.15270 even though the first adverse proposal misses the worst
corner. Check continuous parameter ranges independently.

示例对 ±4 nm 偏差检查全部 16 个角点。第一轮从灵敏度找到 [+4,−4,−4,−4] nm，
追加后再次优化并按 0.25 nm 取整。全部角点复核仍不能排除内部极值。
分数是最小加权余量，不能解读成透射率或批次良率。

弱吸收时，有限层的吸收梯度直接对层内耗散积分和递推场求导。即使某层无损，
改变其厚度也可能改变其他膜层的吸收。单层近似真空、正入射、消光系数
1e−18、波长和厚度均为 600 nm 时，合成吸收对厚度的导数约为
2.0944e−20 /nm。上述数值对照限于单侧入射有限膜系，不涉及背面部分相干模型。

### Partial coherence and weak heating / 部分相干与微弱发热

The finite plate A objective also uses direct dissipation. Terminate
the front stack with μ times the complex rear return (including the
substrate round trip) to get its mean-field loss. Propagate the
derivative with respect to this complex termination as well as all
front thicknesses. Add the reverse illumination variance times the
one-sided reverse absorptance. Differentiate that product, spacer
attenuation and back coating loss, including the feedback factors
in all terms. Use −expm1 of the power exponent for weak attenuation.
The plate thickness and coherence are fixed during this search.

Run `node tests/plateslope.cjs`. With 532 nm, 49° s, μ=0.4 and only
the first front layer carrying extinction 1e−18, the synthetic plate
absorbs a fraction 1.43156e−18. The last rear thickness derivative is
+5.78781e−21 /nm even though both rear films are transparent.
Subtracting outgoing powers can instead give −1.11e−16 for the
absorption. Test front-only, rear-only and substrate-only heating
against thickness perturbations. Physical process and material
uncertainty can be much larger than these arithmetic controls.

有限基底的吸收目标同时计入前膜平均场、反向非相干余量、基底双向衰减和背膜耗散。
求导保留背膜反射对前膜场的影响。示例中两层背膜均透明，调整末层厚度仍会改变前膜
发热。测试分别改变前膜、背膜和基底的损耗来源，固定基底厚度与相干度。

## Shared material drift / 同材料共享偏差

Use [design scenarios](design.md) with strictly positive common and
material factors. Each layer's derivative with respect to its nominal
thickness includes both factors. Bounds and ticks cover all scenarios.
Exchange adds independent offsets in deposited nm to each of these
roots, preserving drift on both faces. A corner audit still covers
only the specified corners.

```python
from os_photonics import solve
job = solve({"task":"examples"})["refine"]
job["stack"]["layers"][0]["material_id"] = "H"
job["scenarios"] = [{"id":"thin","material_relative":{"H":-0.01}}]
out = solve(dict(job, export_cases=True))["result"]
print([(p["condition"],p["meets_limits"]) for p in out["products"]])
```

Pass products directly to coating_batch as candidates. Export selects
the rounded design when quantum_nm is set, otherwise the continuous
result. With exchange this is the selected round over the final scenario
set. Each id encodes ["selected", condition]. To combine several designs
use design with distinct candidate ids. To replay each product against
the original targets, use design with these products as candidates and
no further scenarios. The flag meets_limits checks training only.

共用比例与材料比例均须为正。梯度、工艺范围和步距都纳入两者，exchange
另在实际沉积厚度上叠加独立偏移，角点检验不覆盖连续区间。
export_cases 输出最终入选方案的各工况成品，有步距时选量化结果，可直接
作为 coating_batch 的 candidates。用原 targets 在 design 中复算时清空
scenarios，避免二次施加偏差。meets_limits 仅表示训练指标是否满足。

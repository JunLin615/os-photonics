# Analyzer calibration of a target pupil / 用检偏读数约束目标瞳面

Run `python benchmarks/pupil_analyzer.py` after installation with Node.
Use `python -m os_photonics.pupil_analyzer` with a JSON request on stdin
or call the same function from Python.

```python
from os_photonics.pupil_analyzer import project, solve
# design, observation, assessment and optional budget as in pupil_counts
def row(axis, t, c, split="fit"):
    return dict(analyzer_quv=axis, T=[t-1,t+1], C=[c-1,c+1],
                saturated=False, split=split)

analyzer = dict(source="synthetic lab x,y", full_T=[990,1010], full_C=[790,810],
                dark_T=[5,7], dark_C=[8,10],
                readings=[row([.6,.8,0],606,329), row([0,0,1],906,89),
                          row([.8,-.6,0],556,369,"holdout")])
print(project(**analyzer))
result = solve(design=design, observation=observation, assessment=assessment,
               budget=budget, analyzer=analyzer, common_lab_state=True)
print(result["status"])
```

Use a stationary target beam **upstream** of focusing, obscuration and
the film. The complementary analyzer and target must share the same
normalized laboratory Stokes vector over the full target bandwidth.
Q is x minus y, U is +45° minus −45°, V is twice the imaginary part of
x times conjugated y, normalized by total power. Apply the
[stationary calibration](res2.md) with this basis. Hold fixed the
response of both synchronous ports, dark offsets and total intensity.
Supply hard count intervals, including uncertainty. A reflected sample
or another beam without known polarization transport cannot supply
this calibration. Separately use the [split pilot](pupil_counts.md)
to monitor only the stop. The pilot family error probability is
conditional on the remaining assumptions.

For each unit-disk tangent direction and projected fit axis (a,b),
bound aQ+bU by predicting an analyzer share with axis (a,b,0)
divided by |a|+|b|. Preserve the full Stokes ball including V, both
gain and dark constraints and all fit rows in each feasibility test.
Transform the two outer dyadic bounds back to linear inequalities
with outward rounding. Pass the resulting [a,b,low,high] entries to
[SharedMonitor.assess](pupil_stokes.md) as projections. Rational
polygon clipping keeps a superset of the fitted states. A finite set
of projections can lose information. Optical bounds use floating point.
The box control keeps only the Q and U coordinate intervals and the
degree disk. Neither uses the held counts to narrow a prediction.
In case of holdout_mismatch the conditional optical intervals remain
visible but the top-level status blocks acceptance.

## Synthetic check / 合成结果

[Fixed protocol](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8222619544).
One 1 W lobe centered at (.66,.33) in direction cosines, uniform
95% survival. The reference directly integrates characteristic matrices.
Residuals below are transmitted power minus 4% of surviving power in
mW for the shared calibration hypothesis.

| Q,U,V | Held share and prediction | Reference coarse → fine | Box | Joint |
|---|---|---:|---:|---:|
| −.7,−.5,.3 | .37 in .25227–.74773 | −31.722 → −31.721 | −39.476 to −16.903 | −36.815 to −29.097 |
| .7,.5,−.3 | .63 in .25172–.74828 | 10.259 → 10.266 | −19.074 to 20.739 | −12.019 to 15.743 |
| .2,.1,.8 | .55 in .21060–.78940 | −5.612 → −5.607 | −29.768 to 13.441 | −21.378 to −1.935 |

Joint predictions resolve 2/3 and the box resolves 1/3. The second
case fails the decision criterion despite positive nominal leakage
residual. Increasing each held T by 100 counts causes all three joint
fits to fail without changing fit predictions. No new measurements.

在目标光聚焦、遮挡和入射到膜系之前检偏。要求全波段具有同一实验室
归一化偏振态，双通道同步，扫描中光强、响应与暗偏不变。Q 为 x 减 y，
U 为正负 45° 之差，V 为 x 乘 y 共轭的虚部两倍，均按总功率归一。
不能直接代入另一束光或样片反射后的偏振。分光辅助光另行测遮挡。

只用拟合行在完整偏振球内逐方向求投影区间，连同公共暗偏和响应约束
求外界。projections 每行为 [a,b,下界,上界]，约束 aQ+bU。保留这些条带
可避免各坐标独立取极值。留出不参与收紧，若留出失配，报告中的光学
预测仅供诊断。三组合成留出分别检查检偏份额和泄漏符号，第二组
无法判定，计入失败。原六切 0/3 和 ReS₂ 45° 1/5 均未修改。

See [direct transmission intervals](pupil_matrix.md) for a post-hoc
comparison. 事后复核见[透射区间](pupil_matrix.md)。

For raw target and pilot pairs see [Poisson counts](pupil_poisson.md).
两组原始计数见[泊松模型](pupil_poisson.md)。

Register the instrument with [a separate linear reference](pupil_roll.md).
仪器方位见[独立参考配准](pupil_roll.md)。

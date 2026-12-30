# Analyzer swaps under varying illumination / 变亮度下的检偏交换

Use simultaneous independent dark-free Poisson counts on complementary
ports. Preserve a common normalized laboratory Stokes vector and a
common positive ratio g of T to C full-beam responses. The total flux
can change arbitrarily from one frame to another. Each frame at share
f has means λ g f and λ (1−f) with its own λ. Use raw unclipped
counts. Subtracting estimated darks violates this counting model.
For stable darks and stationary flux see [equal calibration](pupil_poisson.md).

```python
from os_photonics.analyzer_swap import compare
def row(name, axis, t, c):
    return dict(id=name, analyzer_quv=axis, T=t, C=c,
                split="holdout" if name=="h" else "fit")

analyzer = dict(source="synthetic independent Poisson", kind="synthetic",
    frames=[row("a",[-.6,.8,0],40084,167983), row("A",[.6,-.8,0],126353,19418),
            row("b",[0,0,1],168700,44939), row("c",[.8,.6,0],193108,95160),
            row("h",[1,0,0],89851,17965)], swap=["a","A"],
    independent_dark_free=True, simultaneous=True, unsaturated=True,
    common_response=True, panels=4, gain_ratio=[.5,2])
print(compare(**analyzer, alpha=.025))
```

The JSON command `python -m os_photonics.analyzer_swap` runs compare.
Include observation to run solve instead, using the remaining
[pilot and target](pupil_poisson.md) options unchanged. The combined
entry splits total alpha equally. Freeze the settings, errors, risk
and fit/holdout roles before acquisition. Use 3–12 target frames.
The two fit IDs in swap must have exactly opposite calibrated analyzer
axes. A physical 90° roll reverses the linear part only. Verify
the full axis including circular response. The gain and detector
assignment must survive the switch.

## Inference and limits / 推断和限制

Condition on each total and invert the same two-sided binomial
deviance as the [split monitor](pupil_counts.md), including all
held frames in the family size. A zero pair gives [0,1]. The
conditional T probability p satisfies

    p/(1−p) = g f/(1−f)
    f = p/(p+g(1−p))

Opposite analyzers exchange f and 1−f. The product of their two
odds is g² for interior probabilities. Intersect the resulting
interval with gain_ratio using rational bisection. Skip a bound
when an endpoint odds product is indeterminate. Divide the retained
interval into panels equal parts. In each panel enclose f using the
opposite p and g endpoints. Convert shares into linear constraints
on a **single** unit-ball Stokes state. Solve by rational projection.
For fit-only predictions take the outer union across all retained
panels, allowing different gains within a panel. This can widen
the bounds. A nonempty outer set alone cannot certify a common gain.

Audit all frames jointly too. not_excluded requires a common-gain
witness at a panel midpoint. If the relaxed joint sets are empty
report holdout_mismatch, or fit_mismatch for an empty fit.
If feasible relaxed sets survive without a midpoint witness report
unresolved. A reported witness gives rounded numbers. Replay at
adequate precision. The pilot projection uses only fit data even
when a held row invalidates the audit.

## Synthetic check / 合成复核

Run `python benchmarks/analyzer_swap.py` after installation with
NumPy and Node. [Fixed protocol](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8222872302).
Each row below is a separate .05 family, with gain 1.25. Target
counts are drawn. Pilot counts are rounded expected values. The
shared calibration and matrix model follow the earlier synthetic
example. The held axis differs from that example.

| True share | Prediction | Gain range | Reference mW | Shared residual mW |
|---:|---:|---:|---:|---:|
| .80 | .79166–.80675 | 1.21782–1.27505 | −28.137 | −30.354 to −25.144 |
| .25 | .24170–.26112 | 1.19398–1.27487 | 11.290 | 5.023 to 18.661 |
| .65 | .64325–.65600 | 1.23750–1.27987 | −11.240 | −14.842 to −7.177 |

All three share widths meet .05. Joint witnesses reproduce every
conditional interval. Increasing held T by 25,000 rejects each
case with unchanged optical predictions. All three decisions match
point integration at a 4% limit. This is synthetic evidence only.

两路计数同步、独立、无暗且不削顶。各帧总亮度可变，但归一化偏振态和
满束响应比必须共用。交换轴须在 Q,U,V 三维互为相反数，机械转 90°
只反转线偏振分量。不得直接用扣暗后的计数。按每帧总数条件化，用
交换前后赔率乘积约束公共增益平方。分段内放松增益，合并拟合外界。
只有在同一段中点找到共同增益和偏振态才给出联合见证。外界非空却
找不到中点见证时仍未决。留出不参与拟合。上表为三组独立合成试验，
光学余量单位毫瓦，未改变旧的留出结论。

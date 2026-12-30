# Power-only data with coherent feedback / 仅有正向功率数据时的相干反馈

```python
from os_photonics import solve
from os_photonics.power_feedback import bound

point = dict(wavelength_nm=532,angle_deg=45,polarization="s")
record = dict(source="synthetic port powers",kind="synthetic",passive_bounds=True,
              rows=[dict(point,R=.04,abs_error_R=0,T=.5,abs_error_T=.3)])
out = bound(record,**point,rear_R=.64,source="synthetic lossless mirror")
print(out["transmission"])
for key in ("minimum","maximum"):
    q = dict(task="ports",wavelength_nm=532,basis="s",sections=out[key]["sections"])
    right = solve(q)["result"]["outgoing"][1]
    print(abs(complex(*right))**2)
```

Use a calibrated [bounded point spectrum](spectra.md). Select a
single exact wavelength, signed angle and s or p. Repeats intersect.
Only the selected rows enter the bound. Other polarizations including
unpolarized observations are ignored and counted as unused. Missing
R or T spans the passive range. No selected record gives uncovered.
Include any calibration uncertainty in the supplied absolute errors.
Endpoint matrices are mathematical witnesses for this single condition.
They are unsuitable for predicting phase or interpolating a spectrum.

**Required optical assumptions.** The recorded R,T refer to powers
in a single selected mode per side. The sample is passive and reciprocal
with power-normalized waves. Only that rear mode returns, with a
lossless second coupler of reflectance rear_R. All other channels are
terminated. Assume coherent steady illumination, a matched gap and no
near-field coupling. A hemispherical power measurement or a biased
nonreciprocal sample does not establish these hypotheses.

Choose port phases so the first column is (√R,√T). Reciprocity fixes
the other transmission. Passivity requires I−S†S positive semidefinite.
Completing the square for the unknown back reflection b gives

    |(1−R)b + √R T| ≤ 1−R−T.

For R<1 the largest |b| is d=1−T/(1+√R). For R=1 the transmission
vanishes. The unknown loop phase allows both feedback signs. With
u=√rear_R, extrema at fixed R,T are (1−u²)T/(1±u d)².
Both outer bounds use the largest allowed R for each T. The minimum
uses the smallest T. The maximum can be internal. Where R is fixed
check T=(1−u)(1+√R)/u. Where R=1−T check T=1−u². Also check endpoints
and the junction. Very nearly closed rear couplers return unresolved.

The example permits **0.02592 to 0.675** transmitted fraction.
Its maximum occurs at T=0.30 with back reflectance 0.5625 although
the front reflectance is 0.04. Reciprocity alone cannot equate these
two reflectances. An independent [ports](ports.md) cascade checks
both endpoints and a lossless matched etalon checks unity.

只对选定波长、有符号入射角和单个 s 或 p 模式成立。要求无源、互易、
稳态相干，回程仅有一个匹配通道。仪器若只给半球总功率，不能直接套用。
无源约束给出背向反射的可行圆盘。示例中即使正面反射率固定为 0.04，
背面也能达到 0.5625。返回两个可行散射矩阵，用于复算功率极值，
不能据此认定实际器件的反射相位。

# Oxide film transfer / 公开薄膜数据代入

Run `python examples/oxide_transfer.py` offline after installation.
[The fixture](../examples/oxide_indices.json) contains numerical data
from the [refractiveindex.info database](https://github.com/polyanskiy/refractiveindex.info-database/tree/e6d15e364f70de1cad8a96a20f75689f2fba8b21)
([CC0 1.0](https://github.com/polyanskiy/refractiveindex.info-database/blob/e6d15e364f70de1cad8a96a20f75689f2fba8b21/LICENSE)).
Data credited to L. V. Rodríguez-de Marcos, J. I. Larruquert, J. A. Méndez
and J. A. Aznárez, [Optical Materials Express 6, 3622–3637 (2016)](https://doi.org/10.1364/OME.6.003622).
The database describes reactive electron-beam evaporation at 300 °C.
That is a deposition condition, not an operating temperature.

Retain **all** tabulated nk rows with 0.490 ≤ λ < 0.930 µm.
The original files contain [Ta₂O₅](https://github.com/polyanskiy/refractiveindex.info-database/blob/e6d15e364f70de1cad8a96a20f75689f2fba8b21/database/data/main/Ta2O5/nk/Rodriguez-de%20Marcos.yml)
and [SiO₂](https://github.com/polyanskiy/refractiveindex.info-database/blob/e6d15e364f70de1cad8a96a20f75689f2fba8b21/database/data/main/SiO2/nk/Rodriguez-de%20Marcos.yml). The extracts have 34 and
65 rows. Preserve n and k, multiply the wavelength by 1000 for vacuum
nm and interpolate linearly only within each table. Treat them as
published optical constants, without assigning measurement uncertainties.
The database supplies no batch tolerances for this hypothetical stack.

Use the frozen revised ticks from [multiangle.py](../examples/multiangle.py)
in 0.25 nm steps, alternating Ta₂O₅ then SiO₂ from air toward a **semi-infinite**
synthetic substrate n=1.52. No rear return. At 50° compare s and p complex
amplitudes against an independent characteristic-matrix calculation
at 532, 550, 610 and 900 nm. This checks interpolation, ordering and
field propagation, with both methods using the same constants.

At 532 nm for p, T≈0.0440 but R≈0.5743 and A≈0.3818.
For the unpolarized 550–900 nm signal, weight T by wavelength times
synthetic power density and detector quantum efficiency. At 10, 5 and
2.5 nm midpoint steps the predicted count fractions are approximately
0.64528, 0.64550 and 0.64549. Artificially setting k to zero gives
0.90615, 0.91282 and 0.91372. The sparse run keeps alternate source
rows and the final endpoint. This tests numerical sensitivity only.
The zero-k control need not represent any physically realizable material.
No manufacturing or measured-device conclusion follows.

本例把公开的氧化物薄膜光学常数代入假设的 36 层结构。入射侧先高后低，
50°，半无限基底。p 偏振 532 nm 的低透射同时伴随约 38% 吸收。
以相对未镀膜前入射光对应的理想参考电子率为分母，使用完整复折射率时
合成信号通量比约为 0.6455，强行令消光系数为零时约为 0.9137。
若采用 0.70 作为门槛，两种假设会给出相反判定。这里未比较背面、
批次变化、散射、材料误差或实际样机。300 °C 是沉积条件，不能据此
外推任意工作温度。

### Search with the published losses / 保留消光的局部搜索

Run `python examples/oxide_refine.py`. Try a shorter alternative with
eight high/low pairs starting at 61/92 nm. Use 50–110 nm limits after
uniform scale perturbations of 0 and ±1%, a 0.25 nm nominal tick and
at most 65 objective evaluations. The synthetic criteria are worst
532 nm reflectance ≥0.80 over s,p and detector-weighted unpolarized
signal ≥0.70 at **each** specified angle. Reflection is explicit because
a leakage-only target can reward absorption.

Train only at 40° and 50° with 14 nm signal midpoints. Score the live
quantized output separately at 42°,45°,48° and 0,±0.5% with 2.5 nm
midpoints. Report [minimum pump R, signal T at each angle in listed
order]. Retain the frozen 16-layer vector for comparison with the
36-layer transfer even if a new optimizer changes the live solution.
Evaluate both on five angles at 0,±1%. This changes layer count
and thicknesses together. The two designs cannot isolate either effect.

五角度复查中，整体偏薄 1% 时 532 nm 最低反射率从 0.31663 提高至
0.67490，仍未达到 0.80。冻结 16 层的标称 50° 信号为 0.70161，
但偏厚 1% 的 40° 只有 0.57901。把积分步长从 5 nm 减到 2.5 nm，
信号变化最大约 0.000146。网格差并非严格误差界。没有证明最优、
不可行或连续工况合格。工艺和目标是假设，实际制备仍需自己的膜料
和见证片数据。

# Two-beam heating / 双束部分相干吸收

```python
from os_photonics import solve
case = solve({"task": "examples"})["twobeam"]
a = solve(case)["result"]
print(a["total_W"], a["maximum_phase_rad"], a["grid"])
```

Give an [open2d](open2d.md) device with explicit indices and two
same-frequency, same-polarization beams, each with angle_deg and
incident_W_m2 (individual irradiance normal to the ray). Supply
source, length_y_m and center_m as for open2d absorption.
With exp(−iωt), the peak incident Ey (TE) or Hy (TM) of the second
wave has phase `phase_rad` relative to the first at the grid centre.
Moving center_m labels the volume without advancing either phase.
Reversing a TM beam reverses its tangential electric field for
unchanged Hy. Coherence is the modulus of the degree of coherence,
from zero to one. This is a stationary time average.

At each cell form C = Σ w conj(E₁) E₂ using the same conductivity and
quadrature as for each separate loss (σV/2 at TE centres or σV/4
on each TM half cell). Then P = P₁ + P₂ + 2 coherence Re(C exp(iφ)).
The complex cross_W array permits scans without another field solve.
The returned mean_W is the phase average. Extrema and visibility use
the sum of C before taking its modulus. Zero modulation has null peak
phase. Single-beam flux errors do not check the interference term.
The weak-contrast test checks phase sign at an off-centre absorber.

两束同频同偏振光使用相同的显式材料网格，输入强度按各自垂直于传播方向
的平面定义。第二束相对第一束的相位以网格中心的 Ey 或 Hy 为准，移动
中心坐标不自动推进相位。反向 TM 在相同 Hy 下切向电场反号。
coherence 为相干度的模。每格保留以瓦为单位的复交叉项，按上式可重复
扫描相位。热源按 x 最快排列，沿 y 均匀。示例相干度 0.8 时总吸收
1.5952 nW，同相干度扫描范围 1.4680–5.6222 nW。单束通量误差不覆盖
干涉项。仍需加密网格及改变吸收边界评估误差。仅合成示例。

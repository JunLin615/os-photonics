# Coherent slit flux / 相干狭缝通量

After installing with NumPy run `python -I tests/slit_flux.py` and
`python benchmarks/escape_slit.py`. See the
[synthetic registration](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8236712223).
The receiver integrates the signed normal Poynting flux on a plane in
air. No material screen, feedback from an aperture or detector physics
is included. This is a different geometry from the finite x coating strip.

In os_photonics.slit_flux, fields(u,v,s,p) uses one common u=kx/k₀
and arrays of v=ky/k₀ with positive kz. Time dependence is exp(−iωt).
s is along z cross k, p along s cross k (at normal incidence s=y).
Inputs are complex forward amplitudes at y=0 on the receiving plane,
normalized so a single plane wave carries |s|²+|p|² normal flux density.
The four output columns are Ex, Ey, Hx, Hy in scaled units absorbing
impedance and the time-average factor. Pass the array as amplitudes
to integrate with v, vacuum wavelength_nm, center_nm, width_nm and
positive quadrature order. Include quadrature weights in amplitudes.
For spectral density normalized by ∫(|s|²+|p|²)dv=1, multiply fields
by dv/√wavelength_nm on a uniform grid. Parseval then gives unit
all-y power per incident power per unit x. Local interference terms can
be signed. Check both angular and spatial quadrature.

The benchmark keeps x infinite with uniform D510 central thicknesses.
Each line has a Gaussian flux amplitude exp[−(π waist v/λ)²] normalized
on the propagating interval. Rotate polarization from the central ray by
the shortest arc. Cascade coherent s,p film and glass ports to the rear
air face at z=0 for output phases. The v dependence of the glass phase
includes transverse propagation through every return. No x clipping,
evanescent input or broad-band qualification is inferred.

At a centered 2000 nm window the two signal lines average 0.00652–0.07284
over nine geometries. None meets 0.70, although five pass the 0.08
pump electron share alone. Without y clipping five meet both conditions.
The largest absolute per-line power change under joint refinement is
below 3.6e−7. This is a numerical sensitivity check, not a rigorous bound.

固定 kx，以传播区内正向通量归一，计算背面空气侧电磁场的法向
通量，沿 y 在指定窗口积分。支持复振幅叠加，离散积分权重由调用方
计入。合成 D510 使用中心均匀膜，x 无限，保留玻璃内横向传播及相干
往返。三种厚度与三种腰宽中，2 µm 窗口信号全部未达标。无限宽有
五例同时达标。网格差不含严格截断界，不推断真实光阑效率或宽带性能。

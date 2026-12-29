# Equal-aperture nonlinearity / 等光通量双孔径非线性

Run `python examples/aperture_response.py` after installation. Use
`python -m os_photonics.additivity` with the same argument object on
stdin or call `os_photonics.additivity.solve(**case)`.

```python
from os_photonics.additivity import solve, sigma
s = sigma(a=503,b=503,both=1008,dark=3)
case = dict(source="synthetic", reference="one arbitrary flux unit",
            wavelength_nm=525, equal_incoherent=True, unsaturated=True,
            knots=[[1,s,0]], apparent_T=[.5])
print(solve(**case))
```

Use one wavelength, detector setting, common integration time, stable
source and known equal incoherent halves. Subtract the common dark
signal separately from both single-aperture readings and the joint
reading. The ratio of joint signal to the sum of individual signals
minus one is σ(x), with x the incident flux divided by reference flux.
Equal readings alone do not establish equal input flux. Unknown aperture
conditions or saturation preclude this transfer.

Supply increasing [x,σ,absolute radius] knots through x=1. Assume linear
interpolation from σ(0)=0. Let I be the dark-subtracted detector signal.
For G(x)=I(x)/x the additivity equation gives
G(x)/G(x/2)=1+σ(x). Sum ln(1+σ(x/2^j)) for j=0…55 to recover log gain
relative to the low-flux limit. Invert T=I(x)/I(1) for the true fraction x.
Require B=2 max|σ'|/(1+min σ)<1 over the knot bounds. Then
d ln I/dx ≥ 1/x−B > 0 between knots and omitted log gain is at most
B·2⁻⁵⁶. This is a sufficient check only. The returned model interval uses the knot and optional readout bounds
below. It excludes interpolation, truncation and floating-point errors. A zero radius treats a printed knot as exact within the model.

## Evidence / 来源与范围

We transcribed selected numerical facts from K. D. Mielenz,
[Table 3, first determination](https://pmc.ncbi.nlm.nih.gov/articles/PMC6716042/),
[1972 NBS paper](https://doi.org/10.6028/jres.076A.040), converting
display units by 10⁻⁴ on 2026-12-29. Credit to the US National Bureau
of Standards, now NIST. See the [source notice](paired.md) and
[NIST non-SRD terms and disclaimer](https://www.nist.gov/open/license).
These are processed historical observations at 525 nm and reference
photocurrent 3×10⁻⁷ A. Five reported σ entries drive the piecewise model.
Compare three additive corrections from that same series. They are
dependent checks, with no independent raw-current validation.

在 0.2、0.5、0.9 三个表观透射率处，分段线性模型与文献给出的
修正量相差约 +2.16、−0.10、−2.04 百万分点。两种处理的插值模型
不同。不能把这些差值当作硬件准确度，或把该曲线套用到其他仪器。
另以合成暗电流和二次响应独立检查，8 个节点加密到 128 个节点，
三处反演最大偏差由约 1.57×10⁻⁶ 降至 1.37×10⁻⁸。

## Operating flux and correlated calibration / 工作光通量与共用标定

reference_fraction specifies the known unattenuated operating flux
relative to the calibration reference flux. It must lie in (0,1].
It is a physical flux fraction, **not** a ratio of uncorrected readings.
For apparent transmission errors, supply apparent_radius with a
nonnegative absolute radius per T. Use the same wavelength and setup.

For a reference fraction r the predicted instrument ratio at true
transmission x is x G(rx)/G(r). Align nearby dyadic arguments of
the two products by shifting indices and padding either end with
σ(0)=0. Within each paired factor optimize the ratio of positive
affine functions over their shared knot bounds. For fixed other
coordinates it is monotonic or constant in each knot, so corners
suffice. Between pairs relax correlations. Every such relaxed model
still satisfies the derivative test for the numerator. Invert its
upper and lower envelopes at the two readout limits.

合成例取工作参考通量为标定参考的 0.8，σ(0.8)=0.015，其余节点
带不确定度。对半透射，表观读数必为 0.5/1.015。保留共同节点
后可恢复 0.5。误用满通量标定点会使反演偏差超过 0.003。
标定节点之间仍假设线性，不能由这一例验证插值或求未知参考通量。

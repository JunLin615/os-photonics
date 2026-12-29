# Pump and detector envelope / 激发泄漏与探测器响应

```sh
python examples/multiangle.py --export envelope.json
echo '{"signal_profile":"synthetic-counts-550-900","scale_range":[1.0099,1.01],"pump":[{"wavelength_nm":532,"angle_deg":46,"polarization":"unknown","power_W":0.001}],"signal":[{"angle_deg":44.91,"polarization":"p","power_W":5e-10},{"angle_deg":44.91,"polarization":"s","power_W":5e-10}]}' | python -I examples/read_envelope.py envelope.json
```

Use a fresh filename. Send the table and [reader](../examples/read_envelope.py)
to a separate Python environment. No solver imports are needed to evaluate
it. The exporter repeats the design and verification example. It freezes
the revised 36 front layers and one matched rear layer, the transparent
index tables, detector QE, signal spectral density and provenance. The
pump and signal apply to one specimen but use different coherence assumptions.

* scale_range is an assertion about the common coating thickness multiplier.
  Each layer may additionally vary by ±0.05 nm. Substrate thickness is fixed.
* Pump rays supply wavelength_nm, angle_deg, polarization and power_W. Only
  531.99–532.01 nm, 40–50° and scales 0.99–1.01 are enclosed. [anglebound](anglebound.md)
  admits any rear phase. Include out-of-band tails as uncovered watts.
* Each signal row supplies integrated incident power in W, angle_deg and
  polarization. It must have exactly the normalized **shape** of the table's
  signal profile over 550–900 nm and use its QE. The label asserts this
  match. Use separate local s and p powers, or unknown for a worst-case
  mixture with wavelength-independent proportions. No angular interpolation.
  Only the listed bins and scales 1.0099–1.01 are enclosed. Each ray is
  weighted by the model's unfiltered electron rate per watt.
* Intensities add incoherently. No field phases or interference between
  rays are modeled. The output is a range, with passive [0,1] for uncovered
  channels. signal.fraction is relative photoelectron throughput.
  pump.fraction is transmitted optical power fraction. width_status
  describes a quadrature stopping target. The enclosing interval still
  applies if the width remains unresolved. See [bandbound](bandbound.md).

示例的激发角度为 46°，偏振未知；信号为 44.91° 等功率 s,p，固定光谱
和探测器下，相对电子响应包络约 0.723–0.814。扩大到 ±1% 共同厚度偏差时，
激发仍在有效域，信号全部标作未覆盖。42° 位于信号角度空档，即使相邻角度有数据也不插值。
表中仅有合成计算，不能用来推断实际批次合格率。更换光谱、探测器或相干条件需重新计算。

## Can a common exposure work? / 共同曝光时间

Run `python examples/receiver_noise.py envelope.json` after generating
the envelope above. The same optional exposure dictionary works through
the standalone reader. See [request()](../examples/receiver_noise.py) for
all fields. This is a separate, synthetic detector assumption. Each pump
row requires qe_e_per_photon at its wavelength. Never extrapolate the
550–900 nm signal quantum efficiency to 532 nm. Convert pump watts to
electron rate with QE λ/(hc). signal.detected_e_s already includes QE.
Use wavelength-independent delivery fractions between the plate and one
sensing element, separately for each band. Impose the same pump_delivery
on all pump rays. No conversion gain or excess noise.

Subtract the average of N independent equal-duration blank frames from
one signal frame. Assume stationary pump leakage, Poisson electrons and
independent read noise σ per frame. For signal rate S and background rate
B including dark current, SNR = S t / √(S t + (1+1/N)(B t+σ²)).
The worst SNR uses the lowest S and largest B. The mean charge ceiling
uses the largest S and B. Intersect both exposure limits with time_range_s.
common_time_s is null if the box cannot certify an exposure.
largest_robust_pump_delivery brackets the largest admissible residual
pump fraction by bisection, holding signal delivery fixed. Null means
even zero residual pump cannot certify the target. Uncovered rays retain
passive bounds. A failed sufficient condition does not establish a failed
physical specimen. The mean limit gives no probabilistic clipping guarantee.

合成例为 1 mW 激发、1 nW 信号、四帧空白均值相减，目标信噪比 20，
平均电荷上限 20000 电子。激发透射上界约 14.75%，信号电子通量下界约
72.29%，但不再抑制激发光时无法保证共同曝光。若信号全部到达同一感光单元，
激发残余传递比例降至 10⁻⁶，曝光约 0.3051–11.2373 μs 可满足这组假设。
可保证的最大残余比例约 6.677×10⁻⁵。实际滤光会同时影响信号，必须重新给出
传递比例及不确定度。扩大共用厚度到 ±1% 时信号未覆盖，不能沿用该结论。

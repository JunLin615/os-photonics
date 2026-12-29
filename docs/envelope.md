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

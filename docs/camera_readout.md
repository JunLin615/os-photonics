# Read a displaced sensor / 变形探测器读数

Run the installed synthetic example (Node required).

```sh
python -I -m os_photonics --python-example camera_readout | python -I -m os_photonics.camera_readout
```

In Python call camera_readout.extract(result, source=note) on a trusted
camera_heat.return_surface result or converged camera_heat.steady result.
Add calibration, optional response, **new** observations and criterion,
then call camera_readout.solve(**arguments). Follow
[aperture_camera](finite_aperture.md) for CSV and shared-error conventions.
Supply only observations at the displaced condition, with distinct IDs
and correct split labels. Keep all mode IDs and wavelengths. Each signed_W
is integrated incident power in W in row, column, subrow, subcolumn order,
with samples_per_axis subcells along each active edge. No further area
multiplier applies. A negative subcell in a responsive mode or a missing
spectral response prevents acceptance of a complete frame.

Geometry identifies the **reference material pixels**. Use the original
flat-field area to obtain DN/W and assume constant responsivity per watt.
Reported irradiance uses the same reference area. The moved surface
affects captured watts only. Strain or temperature effects on calibration
require separate data. This readout is independent of local thermalization.

With Physics 2ff79c8 run `python -I examples/deformed_readout.py new.zip`.
A synthetic 20% local stretch gives 87.116 DN, checked against a separately
resized aperture. Two held frames give joint chi2 0.02921. The second case
lacks red response and remains unresolved. Replay from the displaced
powers without Physics using
`python -I -m os_photonics.archive replay new.zip --atol 0 --rtol 0`.
Save original mechanical inputs separately for upstream recomputation.

对可信的 return_surface 或已收敛 steady 结果调用 extract，补充标定、
响应、变形后独立观测与判据后传给 solve。逐模式输入按行、列、子行、
子列展开的子格积分瓦，不能再乘面积。以材料像元原始平场面积计算
DN/W，光功率已计入变形，辐照度仍按原面积报告。应变与温度对电响应
的影响需外部标定。负通量或响应缺失时保留未决。示例中合成两帧留出
联合 χ² 约 0.02921，缺红光响应的另一例未决。归档从变形后功率复算，
无需 Physics。若需重算上游，另存原始几何与位移。

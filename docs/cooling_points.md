# Pulsed point heating / 脉冲点热源

Install NumPy for the calculation. The bundled example and this guide
also work without it. In that case solve and the CLI report
missing_dependency with an empty list of gates.

```sh
python -m os_photonics --python-example cooling_points | python -m os_photonics.cooling_points
```

Call os_photonics.cooling_points.solve with the example fields.
Supply a source description, positions points_m in [0,length_m]³,
and one nonnegative integrated power_W in watts per point.
Use a homogeneous cube with conductivity_W_mK and volumetric heat
capacity capacity_J_m3K. The z=0 face stays at bath temperature and
all others are insulated. Each receivers_m box has three [low, high]
intervals in x,y,z in metres. Spatial coordinates use the cube origin.
Translate a centered optical rule before submitting it.

Each history row [a,b,g] applies g times the listed powers from −b
to −a seconds, 0 ≤ a < b and g ≥ 0. Start at bath temperature and
add overlapping pulses. Omit history for a steady load switched off
at zero. total_W is the unscaled sum. energy_J integrates all pulses
and is null for steady heating. Each gate [t,d] starts at positive
time t after zero and averages over d seconds. Use d=0 for an instant.
Optional offsets_s delays each receiver by its own nonnegative time.
Read start_s, rise_K above bath and the series truncation bound tail_K
in input receiver order. Increase order (terms per axis) to check
the bound. Computed does not guarantee positive estimates or meet a
particular accuracy budget. Save the input with the output.

The source distribution stays fixed. No optical conversion, finite
detector response, timing uncertainty, quadrature or floating-point
error is included. See [independent checks](winding_green.md).

以立方体角点为原点，底面恒温、其余绝热。每个点输入积分瓦数，
每个接收区输入三轴上下界。history 每行给出距零点的近端秒数、
远端秒数和非负功率倍率，重叠累加。省略表示稳态关断，能量返回
空值。gates 每行为正起始秒数和非负曝光秒数，零宽度为瞬时。
offsets_s 为各接收区的额外延时。按接收区顺序读取实际起点、
平均温升及谱尾界。需单独判断精度，未包含浮点、光学、仪器误差。

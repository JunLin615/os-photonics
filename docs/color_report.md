# Matched two-color counts / 双色计数

Run after installation. The default path uses only the standard library.

```sh
python -I -m os_photonics --python-example color_report | python -I -m os_photonics.color_report
```

Supply exactly two colors, each with two equally weighted sample
exposures and one reference. Every exposure has an id, ports in
[plus, minus] order and a dark record with its own id, ports and
duration_ratio (blocked time divided by bright time). IDs must be unique.
Use raw counts through 10¹², with known durations. The per-color incident
power_W is the same for both colors. Each sample share p contributes
2p−1 before averaging within its color. The result sums the two signed
powers. Provide a source description and kind synthetic or measured.

Only assert independent, stationary, linear_poisson and unsaturated
for independent fixed-design linear Poisson counts without saturation
and a stable background between each bright and blocked exposure.
Within each color matched_samples means a common positive expected
signal scale N before gain, shared_gain means a common plus-to-minus
gain g for samples and reference, within gain. Sample signal means
are [Ngp, N(1−p)]. The reference has share in reference_share and
scale tN. Set shared_ratio only if one t in reference_scale applies to
both colors. Give separate external justification for these restrictions.

The interval risk applies to one contrast. Allocate risk/24 to each raw
mean using [outward count bounds](pupil_moments.md#smaller-outward-corrections--小步外扩).
Numeric limits are parsed from their decimal strings. Supply exact
fraction strings if needed. Use panels (1 through 1024) to subdivide t.
With dual=true the optional NumPy and SciPy proposal can tighten the
rational projection. If absent the panel result remains available.
Read difference_W as fraction strings with fractions.Fraction. Status
outer only bounds the contrast under the assumptions. A sign of
unresolved includes zero. Conflicting intervals return count_mismatch
or calibration_mismatch. Missing assumptions or nonpositive lower
reference signals leave the result unresolved.

安装后用上方命令复算。每色两次样品等权、一次参考，各配独立暗场。
正负两端给原始计数，暗场时长为亮场的 duration_ratio 倍。两色各有
相同入射功率，输出为两色有符号功率之和，端点用有理数字符串表示。
只有同色样品共用尺度、同色三次共用相对增益、两色共用参考与样品
尺度比且泊松计数假设成立时才使用。未决或冲突不表示通过。示例为
合成期望计数，无实测。可选对偶复核缺依赖时仍返回分片外界。

For the [registered fixtures](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8237350294)
use a numerical installation to generate inputs and either installation
to read them. The generator needs NumPy. The default guide example
uses fixed counts and does not need the generator.

```sh
"$NUM" benchmarks/color_report.py --emit | "$MIN" -I benchmarks/color_report.py --stdin
"$NUM" benchmarks/color_report.py
```

In each environment 80/80 intervals cover +2 µW. The high dose gives
64 positive signs. The other 16 cases remain unresolved. The optional
dual method changes the endpoints, so compare coverage and decisions
separately from exact CLI/API replay in the same environment.

两套环境各有 80/80 覆盖，最高计数档 64 项判正，其余 16 项未决。
精简环境用分片结果，数值环境另求对偶外界，两者端点可不同。

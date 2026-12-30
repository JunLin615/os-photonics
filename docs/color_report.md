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

### Bounded scale change / 两色比例差

Replace shared_ratio=true with shared_ratio=false and
`"scale_gap":0.0005` when independent calibration bounds the absolute
difference of the two reference-to-sample ratios by 0.0005. Both
ratios must still lie in reference_scale. Zero gap recovers equality.
Partition the first ratio and enlarge each panel by the gap for the
second, intersecting with its prior. The optional rational dual uses
the sum of the second scaled reference shares as the local ratio,
with explicit two-sided difference constraints. This concerns count
scale, separate from the plus-to-minus gain within each color.

Run `python benchmarks/color_gap.py` with NumPy and SciPy for the
[finite study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8238069759).
At 16 panels plus dual, the 80 original observations cover the true
2 µW at each gap and give nested intervals. At gaps 0 and 0.0001,
64 are positive. At 0.0005, 0.001 and 0.01 all are unresolved.
For 16 held draws at ratios 1.002 and 1.0015, the correct gap 0.0005
retains truth and resolves positive in all cases. Forcing equality
still reports positive but misses the true value in every case.

两色各自满足原比例范围，另以 scale_gap 限制两者绝对差。原数据
在差上限 0.0005 时全未决，另取真实比例差 0.0005 的独立留出却
16 项均定正。对留出强设比例相等虽然符号相同，却全部漏掉真值。
这是合成样本计数，不能推断实际覆盖率。

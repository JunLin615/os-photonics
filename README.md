# OS Photonics

**Wave optics and computational electromagnetics for AI agents and engineering software**

[Development plan](PLAN.md) · [中文开发计划](PLAN.zh-CN.md) · [Cloud development · Dot 云端研发任务书](CLOUD.md)

Will a dichroic mirror that meets its specification at 45° still separate the two bands in a converging beam? A useful answer needs the coating, the range of incidence angles, the polarization of the light and the uncertainty in the measurements.

OS Photonics aims to compute how a structure changes an optical field. Its scope spans multilayer coatings, diffraction and wave propagation, periodic devices, waveguides and full-wave electromagnetic simulation. The goal is a local, headless engine that can work on a single device or return its response to a larger optical system.

## Local use

Install Node.js 18+ on PATH. The JSON CLI reads stdin and accepts one case or an ordered array. For Python 3.9+ with setuptools >=64 and wheel installed, use `python -m pip install --no-build-isolation .`. Both interfaces run offline. Batch many cases to share one Node process.

```sh
echo '{"task":"capabilities"}' | node os_photonics/cli.cjs
echo '{"task":"film","wavelength_nm":532,"angle_deg":45,"polarization":"s","substrate_n":1.5,"layers":[{"n":[2,0.3],"thickness_nm":80}]}' | python -m os_photonics
node tests/film.cjs
```

```python
from os_photonics import solve
case = dict(task="film", wavelength_nm=532, angle_deg=45, substrate_n=1.5,
            layers=[dict(n=[2,0.3], thickness_nm=80)])
for item in solve([dict(case, polarization=p) for p in ("s","p")]):
    print(item["result"]["A"])  # synthetic example, about 0.31145 and 0.40930
```

## Discover and rerun tasks / 离线发现和复算

```python
from os_photonics import solve
examples = solve({"task": "examples"})
print(sorted(examples))
request = examples["focus"]
print(solve(request)["result"]["samples"][0])
```

Use `echo '{"task":"examples"}' | python -m os_photonics` to obtain the same JSON object from outside the checkout. Each value is a complete synthetic request. Select one or pass a list to solve. The installed tests compare the Python and CLI results for every example. Save the echoed input with results and record the checkout commit to reproduce default settings. The examples demonstrate interfaces and do not establish design accuracy.

安装后用 examples 查看每项计算的完整合成输入，可修改参数后单独或批量复算。保留输入、结果和仓库提交号，以追溯默认设置。选择网格和误差容限时请参阅各模型的限制。

## Long sweeps / 按行批处理

```python
from os_photonics import solve, solve_iter
base = solve({"task":"examples"})["film"]
for outcome in solve_iter(dict(base, wavelength_nm=w) for w in range(500, 551)):
    if outcome["ok"]:
        print(outcome["line"], outcome["data"]["result"]["R"])
    else:
        print(outcome["line"], outcome["error"])
```

`python -m os_photonics --jsonl` accepts one JSON request per physical line on stdin. Each response carries its one-based line number, ok flag and either data or error. Malformed lines and failed calculations do not discard later cases. Exit status is 1 if any line failed. Python solve_iter expects JSON-serializable requests with finite numbers. It reuses one Node process, submitting the next case when the caller continues iteration. It raises for serialization or worker errors. Individual requests and outputs must fit memory. The original array API remains all-or-error.

每行一个独立 JSON 请求。某行格式或计算失败时，保留行号与错误并继续后续请求，命令最终返回非零状态。Python 迭代器复用一个进程，按需逐项读取，每个请求及结果仍需能放入内存。原数组接口保持整体成功或整体报错的行为。

### Coherent isotropic films

Use vacuum nm, exp(−iωt), +z into the stack, incidence in xz, signed angle from the normal in degrees. Supply passive nonmagnetic indices as numbers, [n,k] for n+ik, or {"source":"synthetic","samples":[[500,2,0],[600,2.1,0]]} with linear n,k interpolation and no extrapolation. incident_n defaults to 1 and must be real. Order layers from incidence to the semi-infinite substrate_n. For a coherent back surface include the substrate as a layer and specify the exit medium as substrate_n.

Complex pairs are real and imaginary parts. r,t reference tangential electric field at the first and last interface, fixed +y for s and +x for p even on reflection. Phases in radians are wrapped and null below amplitude 1e-14. Layer fields use the same unit incident amplitude and q = kz/k0. R,T and individual layer A use normal Poynting flux relative to incident flux. T enters the substrate, including any future substrate absorption. A sums finite layers only. balance_error is 1−R−T−A, a consistency check, not an accuracy estimate. Exact longitudinal cutoff is unsupported. Check sensitivity to optical constants, thickness and phase resolution before interpreting fine fringes.

## Development

The owner authorizes Dot and its assigned teams to choose their checks, review their work and merge their own focused PRs into `main` when Git permits. No coordinator sign-off or green advisory CI is required. Report known failures and respect enforced protections. External contributions receive maintainer review. Developers control technical formats and their versions. Formal release numbers, release tags and publication require separate authorization.

## 中文简介

OS Photonics 是面向智能体和工程软件的波动光学与计算电磁学引擎。目标是从材料、膜系和器件结构算出光场响应，结合实测数据校验，再把响应交给整机设计使用。

例如，一片在 45° 入射时达标的二向色镜，放到会聚光束里还能分开两个波段吗？[中文开发计划](PLAN.zh-CN.md)说明这个问题如何贯穿膜系设计、工艺约束和系统仿真。

已提供离线 Python 和 JSON 命令行入口，运行依赖 Node.js。上方示例使用合成材料，计划中仍有未实现的能力。

[云端任务书](CLOUD.md)包含两个项目的启动、分工和交接说明。Dot 和获授权的实施团队可以自主检验、自审并合并各自的 PR，无需等待协调者批准。正式发版需另行授权。

## Other tasks / 其他任务

Use the same solve function with task set to [waves](docs/waves.md), [modes](docs/modes.md), [grating](docs/grating.md) or [beam](docs/beam.md). 同一个 solve 入口支持角谱传播、波导模式、周期光栅与光束加权。膜系按入射顺序排列，真空波长及厚度单位为 nm，复数为实部、虚部对。相位以首末界面的切向电场为准，采用 exp(−iωt)，光沿 +z 入射。层吸收由法向能流差给出，透入半无限基底的功率不计入膜层热源。

[Anisotropic plates / 各向异性膜系](docs/anisotropic.md) · [Finite devices / 有限结构](docs/finite.md) · [Ports / 端口](docs/ports.md) · [Calibration / 工艺与校验](docs/calibrate.md). Use tasks `anisotropic`, `finite`, `ports` and `calibrate` respectively.

## Dichroic example / 二向色镜

Run `python examples/dichroic.py` after installation. Each JSON pair is [532 nm excitation leakage, 550–900 nm mean signal transmission]. The two bands each carry one watt. This synthetic eight-pair mirror uses lossless constant indices and a semi-infinite substrate. Equal s,p incident power, uniform power per degree over 40–50° and per nm over the signal band are modeling choices. This is a one-dimensional angular distribution. A real pupil needs its own directional and polarization weights.

| Design wavelength (nm) | Pump at 45° | Pump over 40–50° | Signal over 40–50° |
|---|---:|---:|---:|
|480|0.05855|0.06978|0.79551|
|490|0.03145|0.03612|0.77269|
|500|0.01991|0.02209|0.74810|

安装后运行上述脚本。输出按激发泄漏、信号透射排列。合成无损膜系使用 8 对高低折射率层和半无限基底，s、p 等功率，入射角及信号波长均匀加权。设计波长从 480 nm 增到 500 nm 可减少泄漏，也会降低信号透射。490 nm 方案的角度与波长中点网格从 8×100 加密至 16×200 后，两项变化约为 0.000063 和 0.000018。这是网格差，未包含材料色散、制造和测量误差。实际瞳面需要按光线方向和偏振重新赋权。设置 `summary=true` 可省略逐条光线的膜内场。

## Coating and device workflows / 膜系与器件流程

- [profile](docs/profile.md) · competing thickness minima / 膜厚多解
- [network](docs/network.md) · complex two-port tables / 复双端口响应表
- [voxel](docs/voxel.md) · cubic dielectric cells / 立方介质单元
- [pupilheat](docs/pupilheat.md) · spatial absorption / 相干膜系吸收分布
- [materials](docs/materials.md) · sourced optical dispersion / 材料色散
- [mie](docs/mie.md) · spherical scattering / 单球散射
- [pupil](docs/pupil.md) · vector beams on films / 矢量光束过膜
- [coupler](docs/coupler.md) · directional coupling / 定向耦合
- [design](docs/design.md) · constrained candidate ranking / 约束下的候选比较
- [delay](docs/delay.md) · group delay and dispersion / 群延迟和色散
- [backside](docs/backside.md) · partial coherence and rear coatings / 部分相干和背面镀膜
- [tolerance](docs/tolerance.md) · fabrication sensitivity / 工艺灵敏度
- [response](docs/response.md) · portable power tables / 可交换功率表

- [farfield](docs/farfield.md) · pupil diffraction / 瞳面衍射
- [dispersion](docs/dispersion.md) · slab group index / 平板波导群折射率
- [cellheat](docs/cellheat.md) · finite device absorption map / 有限结构吸收分布
- [thermo](docs/thermo.md) · temperature and motion feedback / 温度与位移回传

- [oblique](docs/oblique.md) · tilted uniaxial films / 倾斜光轴与斜入射
- [tm](docs/tm.md) · TM grating / TM 光栅
- [multiport](docs/multiport.md) · modal scattering fit / 多通道散射拟合
- [stokes](docs/stokes.md) · partial polarization / 部分偏振

- [coherence](docs/coherence.md) · mutual coherence and interference / 互相干与干涉
- [coupling](docs/coupling.md) · alignment-dependent modal overlap / 装调偏差与模式耦合
- [dipoles](docs/dipoles.md) · small dielectric sphere clusters / 小介质球簇
- [focus](docs/focus.md) · vectorial high-NA focusing / 高数值孔径矢量聚焦
- [channel](docs/channel.md) · weakly guiding channels / 弱导通道波导
- [convergence](docs/convergence.md) · grating grid comparisons / 光栅网格比较

## Optional Physics exchange / 可选热学联算

With [OS Physics at 476ec0c](https://github.com/JunLin615/os-physics/tree/476ec0ca012dd207587163847f843d121e92f2c1) checked out alongside this repository, install both locally with `python -m pip install . ../os-physics` (Python 3.10+). Run `python examples/joint.py`. A synthetic opaque absorber deposits 1 W on a triangle. Two 0.1 W/K links to a 300 K bath set the temperatures of a separate, co-located lossless probe. Physical displacement is prescribed zero. Both models use the same bench origin and axes. The example checks watts, first moment, coverage, distances, bath power, interpolated temperatures and thermal changes in probe properties.

两仓分别安装后可运行上述单向联算。合成热源在三角网格上的节点功率为 0.625、0.375、0 W，两个采样点的温度为 306.25、305 K。探测膜只感受温度变化，未求机械位移、泵浦自热迭代或实际设备性能。独立光学计算不依赖 Physics。


## Laboratory data / 光谱接入

See [CSV import and missing channels](docs/spectra.md). 本地 CSV 导入支持仅有反射或透射的记录，保留原始文件摘要和不确定度。示例均为合成数据。

## Optional steady self-heating / 可选稳态自热迭代

After installing both packages run `python examples/self_heat.py`. The reusable API is `os_photonics.feedback.steady(case)` or `python -m os_photonics.feedback` with the same JSON on stdin. Use the example's input dictionary as a template. Point hits must lie on the specified bench surface within max_distance_m. Each point's local layer n, k and thickness follow constant temperature coefficients within valid_K. The substrate stays fixed. The linear network uses links in W/K with prescribed-temperature sinks. Supply all sources as incident rays. The solver assumes local thermalization and no shape change.

Convergence uses the maximum unrelaxed temperature difference. A small relaxation cannot hide an unresolved result. Inspect status, history, both temperature arrays, projection distances and heat balance. There is no stability or uniqueness guarantee. The synthetic opaque film is independently checked against 0.1 ΔT = 8 / (4 + (2 + 0.02 ΔT)²), giving ΔT ≈ 9.128643 K.

两仓联合安装后，可用上述脚本测试温度影响吸收、吸收反过来改变温度的稳态问题。线性热网络只含热导与恒温节点，所有光学损耗假设在膜面就地转热，基底和几何保持不变。膜层采用给定有效温区内的一阶折射率、消光系数及热膨胀系数。检查迭代状态、未松弛残差与功率平衡。超过步数返回 unresolved，越出材料范围直接报错。未证明解的唯一性与动态稳定性。

## Challenge an angular design / 更换角度样本复核设计

Run `python examples/robust_dichroic.py` for a separate synthetic study. Four eight-pair stacks use linearly tabulated dispersion and 50–110 nm process limits. Test nominal and correlated ±1% thickness. Require worst sampled 532 nm leakage ≤0.15 and mean discrete signal transmission ≥0.70 with equal weights per listed wavelength, angle and polarization. These illustrative requirements use a discrete source, unlike the uniform band integral above. The labels D480 to D510 refer to thickness scales derived from the index at 550 nm.

Choose D500 using 42°, 45° and 48° only. Challenge it on disjoint angles including 40° and 50°, with signal samples every 10 nm from 550 through 900. At 50°, p incidence and −1% thickness, D490 leaks 0.20349 despite passing screening. D500 leaks at most 0.10518 on this challenge set, with a minimum mean signal of 0.72857. D510 has only 0.00339 margin on the signal target. The tested points do not guarantee performance between samples.

脚本单独使用合成色散材料、两种偏振与整体膜厚 ±1% 偏差。不同离散波长、角度和偏振样本等权。筛选时先选 D500，再换一组不重叠的角度并增加波长样本。D490 在 50°、p 偏振和膜厚偏薄时漏光升至 20.35%，超过示例限值。D500 在这组条件下仍满足两项目标。该比较不代表连续区间保证或实测结果。

## Spatial exchange / 空间误差

With both packages installed, run `python examples/spatial_heat.py`. Sample one periodic cell with synthetic peak electric amplitudes in V/m. Integrate absorption in a lossy film, collapse depth onto the front plane and map the integrated powers to two triangles. Refining the optical pixel quadrature from 1 to 8 subdivisions per axis leaves 1.402384 mW and the power centroid unchanged within rounding. The upper-right node changes from 0.43858 to 0.37944 mW. The diagonal crosses pixels, so integrating the nodal weight needs more resolution than integrating total power. The example verifies the independent shape function min(x/L,y/W). The finest value remains a numerical approximation.

两仓联算将单周期相干吸收分布投影到两个三角形。像素细分时总功率与质心稳定，右上节点功率却仍有变化。跨越三角形边界的像素需要进一步细分才能准确分配热源。算例单独核对节点形函数、投影距离及总功率，未模拟膜深温差。

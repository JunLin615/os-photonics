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

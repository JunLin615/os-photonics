# OS Photonics

**Wave optics and computational electromagnetics for AI agents and engineering software**

[Development plan](PLAN.md) · [中文开发计划](PLAN.zh-CN.md) · [Cloud development · Dot 云端研发任务书](CLOUD.md)

Will a dichroic mirror that meets its specification at 45° still separate the two bands in a converging beam? A useful answer needs the coating, the range of incidence angles, the polarization of the light and the uncertainty in the measurements.

OS Photonics aims to compute how a structure changes an optical field. Its scope spans multilayer coatings, diffraction and wave propagation, periodic devices, waveguides and full-wave electromagnetic simulation. The goal is a local, headless engine that can work on a single device or return its response to a larger optical system.

This repository currently contains the design brief. The plans describe intended capabilities. There is no implementation or installable package yet.

## Development

The owner authorizes Dot and its assigned teams to choose their checks, review their work and merge their own focused PRs into `main` when Git permits. No coordinator sign-off or green advisory CI is required. Report known failures and respect enforced protections. External contributions receive maintainer review. Developers control technical formats and their versions. Formal release numbers, release tags and publication require separate authorization.

## 中文简介

OS Photonics 是面向智能体和工程软件的波动光学与计算电磁学引擎。目标是从材料、膜系和器件结构算出光场响应，结合实测数据校验，再把响应交给整机设计使用。

例如，一片在 45° 入射时达标的二向色镜，放到会聚光束里还能分开两个波段吗？[中文开发计划](PLAN.zh-CN.md)说明这个问题如何贯穿膜系设计、工艺约束和系统仿真。

当前仓库仅含规划，尚无可安装的软件包。

[云端任务书](CLOUD.md)包含两个项目的启动、分工和交接说明。Dot 和获授权的实施团队可以自主检验、自审并合并各自的 PR，无需等待协调者批准。正式发版需另行授权。

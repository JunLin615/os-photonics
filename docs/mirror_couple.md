# Prescribed mirror couple / 预设镜面光压力偶

Install a checkout alongside
[OS Physics c02eef56](https://github.com/JunLin615/os-physics/tree/c02eef56d1c519d8b876d8063dbd834e85165fa2).
From the Photonics checkout, with that second checkout at ../os-physics,
run the following in a fresh environment.

```sh
python -m pip install . ../os-physics
python examples/mirror_couple.py
```

Two independent incoherent 1 W beams in vacuum hit ideal reflecting
patches at normal incidence. Incident momentum reverses, giving each
patch 2P/c = 6.671281904 nN along the incident beam and zero absorption.
These integrated point loads are prescribed. No local load is inferred
from an array's net scattering force. The independent monitoring beam
is treated as a probe with negligible load.

Use the right-handed bench frame with origin at the pivot, +z out of
the plane. For positive loading the +10 mm x patch receives +y force
and the −10 mm patch receives −y force. Their illuminated faces lie at
y=−1 mm and +1 mm, with outward normals opposite to the force.
Reverse both incident beams and select the opposite faces for negative
loading. All points have z=0. The two spots have zero resultant.
About the pivot each contributes the same signed x Fy. Translating
the origin cannot change this pure couple.

[Oriented transfer](https://github.com/JunLin615/os-physics/blob/c02eef56d1c519d8b876d8063dbd834e85165fa2/docs/transfer.md)
maps each centroid to three vertices. Check coverage, resultant,
balance, full 3D moment, projection error and dropped force magnitudes
before reducing to a rigid planar wrench. The script rejects both a
0.1 mm miss and reversed normal selection. Both return unmapped_N
equal to zero and unmapped_norm_sum_N equal to 13.34256381 nN.

In the [planar frame](https://github.com/JunLin615/os-physics/blob/c02eef56d1c519d8b876d8063dbd834e85165fa2/docs/frame.md)
fix both pivot translations. A 0.01 N m/rad ground spring is the sole
rotational restraint. An unloaded free member follows rigid rotation.
Check its end rotation, pivot reaction and the spring torque −kθ.
Reflect an independent ray (−1,0) off the rotated monitor normal and
read its angle relative to +x. The expected signed responses are

| sign | Mz (N m) | spring (N m) | rotation (nrad) | monitor (nrad) |
|---|---:|---:|---:|---:|
| + | +1.33425638e−10 | −1.33425638e−10 | +13.34256 | +26.68513 |
| − | −1.33425638e−10 | +1.33425638e−10 | −13.34256 | −26.68513 |

Both magnitudes exceed an illustrative 20 nrad tolerance. Static
small rotations only. No real support, measured data, mirror compliance,
diffraction, heating, servo, dynamics or readout noise is modeled.

两束光各 1 W，真空正入射理想双面反射片，相互非相干。按入射方向
给定两处独立积分力。原点为支承中心，正向工况右侧受 +y 力、左侧
受 −y 力，反向工况两力同时反号。映射前后分别核对合力和关于原点
的力矩，平移原点另验纯力偶不变。刚性台仅传递合力与力矩，转动
弹簧承担反力矩，不把整体散射力拆成虚构的面力。两点同时漏映射时
遗漏合力为零，但遗漏力模长之和为 13.34256 nN，所以拒绝计算转角。
两组监测光偏角绝对值均超过合成容差 20 nrad。该阈值不代表设备指标。

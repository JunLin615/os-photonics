# Absorbing guide section / 有限吸收波导段

```js
const guideheat=require('./os_photonics/guideheat.cjs');
const p=[1,1,1,2,2,1,1,1], z=Array(8).fill(0), a=z.slice();
a[3]=0.05;
const input={source:'synthetic loss',wavelength_nm:1000,polarization:'TE',
  spacing_nm:100,dz_nm:50,index_grid:[p,p,p],k_grid:[z,a,z]};
const r=guideheat(input);
console.log([r.R,r.T,r.A,r.balance_error]);
```

Synthetic single lossy cell. R ≈ 0.00006421, T ≈ 0.984047 and
A ≈ 0.0158893. Run `node tests/guideheat.cjs` for lossless regression,
two polarizations, heat localization and independent film comparisons.

单吸收格合成算例，反射率约 0.00006421，透射率约 0.984047，吸收率约
0.0158893。测试覆盖无损回归、两种偏振、热源定位及独立膜系对照。

## Scope and exchange / 适用范围与交换

Use [guide2d](guide2d.md) grids, coordinates, open longitudinal leads
and reflecting transverse walls. Supply source and dimensionless
`k_grid` matching `index_grid` so the complex index is n + iκ for
exp(−iωt). Require n > 0 and κ ≥ 0, with both end rows exactly lossless.
Assume nonmagnetic, isotropic, linear materials. Retain original grids
and material provenance. Use this operation for absorption. The original
guide2d and guidebox kernels remain real-index calculations.

Launch one propagating [guidebox](guidebox.md) channel of order 0 by
default from side left or right. The unit incoming power is 1 W/m
along invariant y. The order refers to the full propagating box basis
of that lead and can identify a radiation channel. basis and outgoing
use the original reference planes and discrete power normalization in
√(W/m). field[z][x] gives complex peak Ey (TE, V/m) or Hy (TM, A/m).
R and T sum **all** outgoing propagating channels on each side.

沿用 guide2d 网格、坐标和纵向开放、横向反射的边界。注明来源，提供实部
index_grid 和同形状的无量纲消光系数 k_grid，复折射率为 n + iκ。要求 n
为正，κ 非负，首末行严格无损。限非磁、各向同性线性介质。保留原网格及材料
来源。原 guide2d 与 guidebox 仍采用实折射率。可从左或右入射，默认左侧第
零阶，按引线全部传播盒模排序，可包含辐射盒模。沿 y 不变，入射功率 1 W/m。
复场为 TE 的 Ey 或 TM 的 Hy 峰值相量。反射和透射均计入所有传播通道。

## Joule heating / 焦耳热

Let h and d be transverse and longitudinal pitches in metres,
k₀ = 2π/λ₀, ε = (n+iκ)² and Z₀ the vacuum impedance.

- TE uses cell loss density k₀ Im ε |Ey|²/(2Z₀).
- TM uses the common face flux q ΔHy / Δs, with
  q = 2/(ε₁+ε₂). The associated tangential electric field magnitude
  is Z₀ |q ΔHy/Δs| / k₀. Each adjacent cell receives its own Im ε
  times the electric intensity over a half cell for this component.
  Each component's two faces cover the cell. The exterior transverse
  wall has Hy = 0 half a cell away. This split follows
  −Im q = |q|² (Im ε₁+Im ε₂)/2 and leaves lossless cells unheated.
- heat_W_m[z][x] is each cell's deposited power per metre in y.
  heat_W_m3 is that value divided by h d. Coordinates x_nm and z_nm
  give cell centers. A is the sum of deposited powers divided by
  input_W_m. balance_error independently evaluates 1−R−T−A.
  Scale powers and densities by the physical incident W/m relative
  to the 1 W/m drive. No interpolation onto another mesh is assumed.

按米制横向 h 和纵向 d 计算。TE 直接由单元电场模方及介电常数虚部得到热源。
TM 用相邻单元的复面系数和 Hy 差分恢复切向电场，各侧按自身介电常数虚部
分摊对应半格的焦耳热。横向外壁距单元中心半格，Hy 为零。无损单元不分摊热量。
heat_W_m 为单元每米 y 长度的功率，除以单元面积即 heat_W_m3。坐标为
单元中心。独立检查两端净能流与热源积分的差额。实际功率与热密度按入射
线功率相对 1 W/m 的比例缩放。未假定其他网格上的插值方式。

## Independent limit / 独立极限

At 1000 nm a uniform 300 nm layer of index 1.6+0.1i in vacuum
separates into transverse sinusoids. Match [film](film.md) incidence
by k₀ sin θ = 2 sin(π/(2Nx))/h for the first discrete box mode,
Nx = 8 and h = 100 nm. Refining d from 15 to 7.5 nm reduces the
absolute A error from 8.64×10⁻⁴ to 2.15×10⁻⁴ for TE and from
7.33×10⁻⁴ to 1.83×10⁻⁴ for TM. Energy closure cannot certify that
individual cells resolve a skin depth or that transverse walls are distant.

真空中 300 nm 厚均匀吸收层的横向离散正弦模可独立对应到斜入射薄膜。
按上式匹配横向动量。纵向间距从 15 nm 减半到 7.5 nm，TE 与 TM 吸收率
绝对误差均降至约四分之一。能量闭合不能保证已分辨趋肤深度或排除横向壁影响。


## Cartesian heat transfer / 笛卡尔热源

```python
from os_photonics import solve
case = solve(dict(task="examples"))["guideheat"]
source = dict(length_y_m=1e-4, incident_W=1e-3, reference_m=[0, 0, 0])
r = solve(dict(case, polarization="TM", exchange=source))["result"]
print(r["exchange"]["total_W"], r["exchange"]["grid"]["shape"])
```

reference_m in the bench frame locates x = 0, the middle of the
extrusion along y and the first row centre at z = 0, independent of
launch side. The optical solution retains 1 W/m normalization. Only
exchange quantities use the specified total incident watts over the
uniform length_y_m. Each cell is quartered in x,z. TE loss is uniform.
Each TM face contribution is uniform on the adjacent material half-cell
and split equally between its two quarters. This retains the first
moments of that discrete distribution. The receiver uses SI lengths,
generation_W_m3 and x-fastest order. Its origin is the lower corner.
This mapping makes no claim about finer physical variations.

运行 `python examples/guide_exchange.py`，另需固定版本的 OS Physics。
合成 TM 输入 1 mW、沿 y 长 0.1 mm，单格吸收约 10.205 µW。
热网格为 16×1×6，沿 x、z 分辨每个光学单元的左右与前后半格。
从另一端激励时，在此对称样例中 z 向热矩反转。对固定一侧温度、
其余面绝热的均匀导热体，检查环境功率和对面平均温升。电磁场仍按
1 W/m 归一化。热网格加密没有改变原光学网格分辨率。

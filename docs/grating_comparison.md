# Finite-cone stripe benchmark / 条纹光栅有限接收锥对照

Install the package as described in the [README](../README.md).
From the checkout root, run the following command. It calls the
installed Python API and writes one JSON document to stdout.

按[首页说明](../README.md)安装软件包，在仓库根目录执行以下命令。
程序调用已安装的 Python 接口，在标准输出写入一份 JSON。

```sh
python benchmarks/grating_comparison.py
```

## Physical setup / 物理设置

Use synthetic, lossless indices, 532 nm vacuum wavelength and 1 W incident
normal power per simulated cell. A centered ridge of index 1.5 spans one
third of a 700 nm period. The groove index is 1. The layer is 100 nm
thick, with incidence from air at 12° toward +x and a semi-infinite
substrate of index 1.3 on +z. The pattern is invariant along y. Use +y
electric polarization for TE and tangential +x for TM. The [2D lattice](lattice.md)
has one row [1,1.5,1]. The [TE](grating.md) and [TM](tm.md) stripe
solvers use the exact same profile with more Fourier harmonics.

合成无损算例的真空波长为 532 nm，每个仿真周期单元的法向入射功率
为 1 W。周期为 700 nm，居中凸条折射率 1.5，占周期三分之一，沟槽折射率
为 1。层厚 100 nm，光从空气沿朝 +x 倾斜 12° 的方向入射，+z 侧为折射率
1.3 的半无限基底。图案沿 y 不变。TE 电场沿 +y，TM 切向电场沿 +x。
[二维晶格](lattice.md)使用单行 [1,1.5,1]，[TE](grating.md) 和 [TM](tm.md)
条纹求解器在相同剖面上保留更多傅里叶级次。

An ideal circular receiver in the substrate points along +z and has
numerical aperture 0.8. For an infinite periodic pattern, each propagating
order contributes a discrete angular power. Sum T times incident watts
where the normalized transverse wave vector has magnitude at most NA.
The order powers already include normal flux factors. No extra solid-angle
or cosine weighting applies. This assumes angularly resolved collection,
with no clipping from a finite illuminated patch or subsequent optics.

基底内理想圆形接收锥轴线沿 +z，数值孔径为 0.8。无限周期结构的每个
传播级贡献离散角功率。将归一化横向波矢模不大于 NA 的各级 T 乘入射
瓦数求和。各级功率已包含法向能流因子，无需再乘立体角或余弦权重。
假设接收端按方向分辨，未计有限照明光斑或后续光学系统的截光。

Only y order zero carries power. Of the x orders −1,0,+1 propagating
in the substrate, −1 and 0 enter the receiver. The −1 order enters
at NA = |sin(12°) − 532/700| ≈ 0.552088309. The script repeats the
sum at that boundary ±0.000001 and checks the difference against the
single-order power. It also checks the public collect task on the first
grid, complete transmission, device balance, signed order directions,
and the invariant y limit. A 100 µW absolute threshold on the matched
basis comparison is a regression check specific to this example.

仅 y 方向零级携带功率。基底中 x 方向传播级为 −1、0、+1，其中 −1 和 0
进入接收锥。−1 级进入边界为 NA = |sin(12°) − 532/700| ≈ 0.552088309。
脚本分别在该值加减 0.000001 时求和，将差值与单级功率核对。另在首组
网格核对公开的 collect 接口，同时检查总透射、器件功率平衡、有符号级次
方向和 y 不变极限。相同傅里叶基底对照采用 100 µW 绝对容差，仅用于
此样例的回归检查。

## Numerical evidence / 数值证据

The following values were computed by running the public JSON kernels
in V8 with equivalent order sums. Native Python execution was unavailable
during preparation. M is the maximum absolute order per periodic axis.
N is the axial slice count. The last stripe row is the numerical reference.

下表数值来自 V8 中的公开 JSON 求解内核和等价级次积分。编写时未能执行
原生 Python。M 为每个周期方向的最大绝对级次，N 为厚度方向切片数。
最后一行条纹结果作为数值参考。

| Model / 模型 | M | N | TE collected / 收集 (W) | TM collected / 收集 (W) | TE edge step / 边界跃变 (W) | TM edge step / 边界跃变 (W) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Lattice | 1 | 32 | 0.893405322 | 0.970345631 | 0.029639984 | 0.013265108 |
| Lattice | 2 | 32 | 0.885063381 | 0.964059224 | 0.036088934 | 0.017736317 |
| Lattice | 2 | 64 | 0.885037264 | 0.964051198 | 0.036111485 | 0.017747768 |
| Stripe | 2 | 64 | 0.885036977 | 0.964041936 | 0.036122767 | 0.017753700 |
| Stripe | 8 | 128 | 0.885058599 | 0.963478546 | 0.036473252 | 0.018284134 |
| Stripe | 12 | 128 | 0.885052538 | 0.963470983 | 0.036476936 | 0.018299220 |
| Stripe | 12 | 256 | 0.885050952 | 0.963472209 | 0.036476229 | 0.018298834 |

At M=2,N=64 the two axial formulations differ by 0.287 µW for TE
and 9.262 µW for TM. Against the finer stripe reference the lattice
differs by −13.688 µW and +578.989 µW respectively. The TE aperture
step differs by −364.744 µW even though the collected total is close.
Errors in separate orders can cancel. In the reference itself, changing
M from 8 to 12 at N=128 changes collection by 6.061 and 7.563 µW.
Doubling N at M=12 changes it by 1.586 and 1.226 µW. Both solvers
share Fourier truncation and the same material model. These differences
do not bound remaining error or validate general two-dimensional patterns.

在 M=2、N=64 时，两种轴向离散的收集功率差为 TE 0.287 µW、TM 9.262 µW。
与较细条纹参考相比，二维晶格分别偏差 −13.688 µW 和 +578.989 µW。
TE 总收集功率相近，但边界跃变偏差仍有 −364.744 µW，级次误差可能互相
抵消。条纹参考自身在 N=128、M 从 8 增至 12 时，收集功率变化为 6.061
和 7.563 µW。在 M=12 时将 N 翻倍，变化为 1.586 和 1.226 µW。两种方法
共用傅里叶截断和材料模型。这些差异无法限制剩余误差，也不能证明一般
二维图案的精度。

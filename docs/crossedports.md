# Bidirectional diffraction ports / 双向衍射端口

Run `node tests/crossedports.cjs`. From the repository root:

```js
const solve = require('./os_photonics/crossedports.cjs')
const r = solve({source:'synthetic',
  device:{period_nm:900,period_y_nm:820,wavelength_nm:560,
    angle_deg:4,azimuth_deg:23,thickness_nm:75,indices:[[1,2.3],[1,1.4]]},
  incident:[
    {side:'front',m:0,n:0,polarization:'s',amplitude_sqrt_W:[1e-5,0]},
    {side:'rear',m:1,n:1,polarization:'s',amplitude_sqrt_W:[0,1e-5]}
  ]})
const j = r.ports.findIndex(p=>p.side==='rear' && !p.m && !p.n && p.polarization==='s')
console.log(r.outgoing[j],r.reciprocity_error,r.unitarity_error)
```

Each propagating order in a transparent half space contributes two
orthogonal channels. ports specifies the row and column order of S.
S maps incoming to outgoing complex [real,imaginary] amplitudes.
Squared magnitude is **watts per period cell** through a z plane.
Specify a sparse incident list with distinct channel labels. Omitted
amplitudes are zero. Omit the list to compute just the matrix and checks.
A device is a [crossed](crossed.md) profile or layer stack with one
wavelength and Bloch carrier. Both zero orders must propagate.
No spatial reconstruction or evanescent ports are exported.

每侧透明半空间的各传播级提供两个正交通道。ports 给出 S 的行列顺序，
入射向量乘 S 得到出射向量，复数按实部、虚部排列，振幅模方为通过
一个周期单元 z 截面的瓦数。incident 可只列非零通道，不可重复。省略
时计算矩阵和检查量。device 采用 crossed 图案或层堆，固定波长与布洛赫
载波，两侧零级均须传播。不输出空间重建或倏逝端口。

## Frames and phases / 坐标与相位

The front exterior is at smaller z. The lateral wavevector is the
carrier plus 2π(m/Px,n/Py) on **both** sides. Use exp(−iωt), common
lateral origin (0,0) and default planes at z=0 and total thickness.
reference_shift_nm = [front,rear] adds nonnegative outward distances
in homogeneous exteriors. With Dⱼ = exp(i 2π qⱼ shiftⱼ/λ) the matrix
becomes D S D. q_over_k0 is the positive dimensionless axial magnitude.

For each channel, incoming and outgoing are unit directions. E_in and
E_out are real unit electric vectors, not electric amplitudes. The s
direction is shared in both directions and p has the same tangential
sign for in and out. Thus a reflected p **row** changes sign relative
to crossed. This convention agrees with [filmports](filmports.md) on a
uniform device. Reverse illumination flips the layer sequence and
exchanges the half spaces at the same tangential momentum. Keep all
x,y shifts fixed. Match index, basis, order labels and reference planes
before reusing S. Propagating channels alone cannot model near-field
coupling across a short gap.

前侧位于较小 z。两侧均取载波横向波矢加 2π(m/Px,n/Py)，统一横向
原点，时间因子 exp(−iωt)。默认参考面在入口与出口，reference_shift_nm
按前后次序给出外移距离，作用于入射和出射两端。q_over_k0 为正的归一
轴向波数。incoming 和 outgoing 是单位方向，E_in 和 E_out 为单位电场
基。s 方向共用，p 保持相同切向符号，因此相对 crossed 要反转反射
p 行符号。反向求解调换外介质，倒置层序，保持横向动量及平移。复用
前须匹配折射率、偏振基、级次和参考面。仅传播级不足以级联小间隙
近场耦合。

## Audits / 核验

Reciprocity pairs the device at opposite carrier with labels (−m,−n),
transposes the matrix and aligns axes on both ends. reciprocity_error
is the largest absolute entry discrepancy. At zero carrier reuse S with
the reciprocal permutation. loss = I − S†S. unitarity_error is its
Frobenius norm and includes **physical absorption**. passive_at_1e_8
requires a successful positive Cholesky factorization after adding 10⁻⁸ I.
deficit_W = incident_W − outgoing_W includes numerical errors. Check
harmonic convergence separately. The work limit is 110000 in units of
layer count × (2H+1)⁶ per solve including opposite carriers.

互易检验使用反号载波，映射 (−m,−n) 并对齐两端基后转置比较，报告最大
元素绝对差。零载波可复用同一矩阵。loss = I − S†S，其 Frobenius 范数
unitarity_error 包含真实吸收。passive_at_1e_8 检查加 10⁻⁸ I 后能否作正定
分解。deficit_W 是入射与出射功率之差，含数值误差。谐波收敛须另查。
预算含反向载波，共 110000 单位，每次求解按层数乘 (2H+1)⁶ 计。

In this synthetic H=1 example, 36 channels carry 200 pW total incident
power. The outgoing rear zero-order s channel carries 75.248 pW versus
77.368 pW for incoherent addition. Maximum reciprocity discrepancy is
about 2.4×10⁻¹³. Tests compare all complex film coefficients and independent
layer absorption fractions under two-sided illumination, translated
vacuum phases for each order and same-side coherent power.

合成 H=1 算例共 36 个通道，总入射功率 200 pW，后侧零级 s 输出
75.248 pW，非相干相加则为 77.368 pW。最大互易差约 2.4×10⁻¹³。
测试另核对双侧膜系复矩阵与独立层吸收比例、真空各级参考面相位以及
同侧相干功率。

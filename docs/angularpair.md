# Two-line angular response / 双谱线角接收响应

Run `node tests/angularpair.cjs` to reproduce the synthetic check.
Use two sequential apertures on the same stationary beam. Each row
of matrix is one aperture and columns are the two lines in increasing
wavelength order. Entries are collected fractions of incident power,
including **all** accepted orders. Overlap is legal across exposures.
Do not add the two readings as a simultaneous power budget.

两次观测针对同一稳定光束，依次改变孔径方向。matrix 逐行对应两次
设置，逐列对应按波长递增的两条谱线。系数为相对各自入射功率的收集
比例，包含孔径内的所有级次。两次观测的视场可重叠，不能将读数之和
解释为同时收集的总功率。以下数值均为合成数据。

```js
const pair = require('./os_photonics/angularpair.cjs')
const lines_nm = [520,526]
const observation = pair({
  source:'synthetic',
  device:{period_nm:600,thickness_nm:80,fill:0.5,ridge_n:1.5,groove_n:1},
  lines_nm, powers_mW:[1,0.5], noise_mW:[0.0001,0.0001],
  divergence:{half_angle_deg:0.55,azimuths:2},
  receivers:lines_nm.map(w=>({
    axis:[w/600,0,Math.sqrt(1-(w/600)**2)],na:Math.sin(0.45*Math.PI/180)
  }))
})
console.log(observation.matrix,observation.signal_mW,observation.sensitivity)
```

Use [rayleighband](rayleighband.md) lines-mode conventions for the
normal uniform source cone, unit Stokes vector, exterior indices and
fixed laboratory axes. The solver runs once per setting with equal
line weights to extract per-line coefficients. It then applies powers_mW.
Supply two nonnegative incident powers and two absolute receiver noise
allowances noise_mW. Detector gain, background, saturation, finite line
shape, drift, finite grating extent and coherence between rays are outside
the model. There is no reference monitor or sample throughput fit.

沿用 [rayleighband](rayleighband.md) 的正入射均匀立体角光源、单位
Stokes 向量、外介质及实验室接收轴。每次设置用等权双谱线提取逐线系数，
再乘各自入射功率 powers_mW。noise_mW 是两次观测的绝对读数噪声幅度。
两组功率均须非负。未包含探测器增益、背景、饱和、线形、漂移、光栅有限
尺寸和射线间相干性。这里无需监视通道，也不拟合样品透过率。

| Receiver / 接收 | 520 nm | 526 nm | Signal / 读数 mW | Leakage / 串扰占比 |
|---|---:|---:|---:|---:|
| 1 | 0.00832626 | 0.00243874 | 0.00954563 | 12.77% |
| 2 | 0.00241738 | 0.00793890 | 0.00638683 | 37.85% |

Each receiver points at the corresponding normal-incidence +1 direction.
wrong_to_intended divides the off-diagonal coefficient by the diagonal
one. leakage_mW weights the undesired line by its actual power and
leakage_fraction divides that contribution by the total reading. Zero
denominators give null. Identical matched flat receivers transmit both
lines equally and produce no sensitivity estimate.

两个接收轴各对准一条线的正入射 +1 级。wrong_to_intended 是非对角与
对角系数之比。leakage_mW 按实际功率计算另一条线的贡献，再除总读数
得到 leakage_fraction，零分母返回 null。两个相同的匹配平板接收设置
对两条线同等透射，无法反演，sensitivity 为 null。

## Conditioning and sampling / 条件数与采样

Let A be matrix, p incident powers and e noise_mW. Forward readings
are Ap. With independent entry perturbations bounded in magnitude by
E = changes, nominal inversion has componentwise worst-case errors

    |A⁻¹| e + |A⁻¹| E p.

changes sums absolute radial, azimuthal and harmonic collection changes
and the geometric coverage discrepancy. Optional receiver_harmonics
adds per-step absolute and radial correction changes. This is a sensitivity
scenario only. Correlated errors, missing features or slow harmonic tails
can invalidate an interpretation as calibrated bounds. The condition
number uses the infinity norm. A perturbation_norm of ‖|A⁻¹| E‖∞ below
one guarantees full rank within this scenario. above_error compares each
input with its own combined_mW. Inspect optical_status separately.
Neither criterion establishes experimental resolution.

设 A 为接收矩阵，p 为入射功率，e 为读数噪声幅度。假设矩阵系数各自
独立扰动且幅度不超过 E = changes，用名义逆矩阵反演产生的各分量最大
误差见上式。E 累加径向、方位、谐波收集功率变化与几何检查差，选用
receiver_harmonics 时还计入逐步绝对变化和径向修正差。这只是灵敏度
假设。相关误差、漏采和缓慢收敛的谐波均会影响解释。无穷范数条件数
约为 1.921，perturbation_norm 小于一可保证此假设下仍满秩。above_error
比较各线入射功率与各自 combined_mW。须另查 optical_status。上述检验
不能证明实验分辨率。

The test clips the projected receiver ellipse against the shifted source
disk at fixed outgoing y, and integrates over the overlap using 4×4 Gauss
nodes and mirror symmetry. It agrees within 3×10⁻⁷ per coefficient using
the same H=2 conical solver. Enumerating all 64 error corners reproduces
combined_mW of 0.01894 and 0.01878. The analytic matched limit separately
tests loss of rank.

测试在固定出射 y 方向余弦下求接收椭圆与平移光源圆盘的交集，利用镜面
对称和 4×4 高斯积分独立核对四个系数，偏差均小于 3×10⁻⁷。两者共用
H=2 的 conical 求解器。枚举误差盒全部 64 个顶点复得两线最大功率误差
约 0.01894 与 0.01878 mW，并另用匹配介质解析极限检验秩亏。

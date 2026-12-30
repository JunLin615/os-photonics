# Port phase consistency / 端口相位一致性

```js
const portgauge=require('./os_photonics/portgauge.cjs');
const b={wavelength_nm:1000,channels:['L','R'],reference_planes_nm:[0,1000]};
const z=[0,0],o=[1,0],i=[0,1];
const input={reference:{...b,source:'synthetic through',S:[[z,o],[o,z]]},
  target:{...b,source:'synthetic shifted',S:[[z,i],[i,z]]}};
const r=portgauge(input);
console.log(r.status,r.max_residual,r.phase_product_identifiable);
```

## English

Can two scattering records agree after lossless phase changes at the
ports? At **one** vacuum wavelength use the same 1–16 ordered channels,
physical power normalization, directions and polarizations. Use exp(−iωt)
and time-reversed incident and outgoing mode pairs. S has outgoing rows
and incident columns. For each of reference and target supply source,
wavelength_nm, channels, reference_planes_nm and complex S in [real,imag]
pairs. Values of S are dimensionless. Keep plane coordinates in the
same lab frame. Known lead propagation can first be accounted for with
[portdata](portdata.md). Align mode order with [porttrack](porttrack.md)
if needed. Neither the order nor the propagation distance is fitted here.

The hypothesis is T = D S D, with D diagonal and |Dᵢ|=1. A matched,
lossless reference-plane translation or independent phase choices for
time-reversed port pairs have this form. The two matrices need not
themselves be reciprocal or unitary. Gain changes, mismatches, mixing
and independent input/output calibrations need other models. A compatible
result cannot prove the hardware unchanged, distinguish a lead from
a phase convention, or unwrap a physical length. Plane coordinates are
retained as metadata. No propagation constant is inferred.

**Errors.** Each record may specify a common nonnegative absolute_error
or a matrix absolute_error_bounds of complex-distance radii. Keep the
basis and evidence for bounds with source. Defaults are zero. Statistical
RMS errors are not deterministic limits. Each entry gets the sum e of
both radii plus numerical tolerance (default 10⁻¹⁰). This models
independent disks and can be conservative for correlated measurements.
Check passivity, normalization and physical consistency separately.
No extra error field such as phase_only_error is included automatically.

For u=|Sᵢⱼ|, v=|Tᵢⱼ|, reject if |u−v|>e. If e≥u+v the entry supplies
no phase information. Otherwise φᵢ+φⱼ lies on the circular arc centered
at arg Tᵢⱼ−arg Sᵢⱼ, with half-width

    2 asin √((e²−(u−v)²)/(4uv)) .

Each informative entry is a graph edge, including self-loops and
separate constraints from opposite directions. A spanning tree fixes
representatives without wrapping its edge intervals. In a bipartite
component, opposite phase shifts on the two partitions preserve every
observed product (continuous freedom). An odd cycle or reflection fixes
twice the root angle in the exact-data limit, leaving a common sign.
Independent components retain independent signs. The Boolean matrix
phase_product_identifiable describes **structural** identifiability from
this graph for exact phases. It does not bound uncertainty at finite
tolerance. For the through example only the off-diagonal products are
identifiable. Never use the returned arbitrary split to calibrate a
reflection without more information.

**Feasibility.** First test central tree phases. If necessary, enumerate
the remaining cycle wraps compatible with current bounds. For residual
angles xᵢ relative to tree offsets use xᵢ=(yᵢ−yᵢ₊ₙ)/2. An upper limit b
on xᵢ+xⱼ becomes two constraints yᵢ−yⱼ₊ₙ≤b and yⱼ−yᵢ₊ₙ≤b. Reverse
both for lower limits. This is exact because any solution x lifts to
y=(x,−x), and the difference recovers x. Update shortest paths as each
constraint is added and prune inconsistent cycles. A common sign lets
one restrict each root residual to ±π/2. The final witness is checked
directly against every complex entry.

- compatible returns a phase_rad and complex factors witness, predicted_S
  and max_residual. This is a feasible representative, without a least
  squares optimality claim.
- incompatible reports magnitude or phase_closure. When available,
  first_conflict illustrates one failed wrap branch, with zero-based
  entry and residual phase arc relative to tree_offset_rad. The argument
  for rejection requires exhausting every branch.
- unresolved indicates the max_branches limit (default 512, 1–4096) or
  a failed numerical witness check. Comparisons use small floating-point
  guards. Repeat borderline cases at justified measurement tolerances.

Run `node tests/portgauge.cjs`. Two synthetic symmetric unitary
four-ports have identical entry powers of 1/4 and differ by an interior
phase of 0.37 rad. The unchanged first row and reflection force all
products to one. The test rejects that difference, accepts arbitrary
reference changes, and checks data straddling the ±π branch cut.

## 中文

比较同一真空波长下两组散射数据。reference 和 target 各提供 source、
wavelength_nm、channels、reference_planes_nm 以及用实虚数对表示的无量纲 S。
采用 exp(−iωt)，列为入射、行为出射，同一通道入射与出射基互为时间反演。
1–16 个通道须保持相同顺序、物理功率归一、方向与偏振。参考面坐标使用同一
实验室坐标系。已知引线可先用 portdata 处理，场形匹配参见 porttrack。

检验是否存在单位模对角阵 D，使 T = D S D。该模型允许无损匹配引线或端口
相位约定变化，不要求器件本身互易或无损。未处理增益、失配、模式混合或收发
独立标定。相容只能说明相位变化足以解释数据，无法证明器件未改变、区分引线与
约定变化或唯一求出物理长度。参考面坐标保留作追溯，不据此推断传播常数。

两组数据可分别提供统一绝对误差 absolute_error 或逐元素复平面距离界
absolute_error_bounds，默认零。来源应记录依据。每项将两组界与 tolerance
（默认 10⁻¹⁰）相加得到 e。假设独立误差圆盘，相关误差下可能偏宽。
均方根噪声不能直接作为上限，phase_only_error 等其他字段不会自动加入。
功率归一、无源性和物理可行性需另行核查。

按上式由两边幅值及误差界计算相位和允许弧。幅值差超过 e 时拒绝，幅值和
不超过 e 时无相位约束。其余条目构成图，包括反射自环和正反向约束。二分图
两个分区可作相反的连续相移。奇环或反射可在精确数据下固定根相位的两倍，
保留共同正负号。不同连通分量的符号独立。phase_product_identifiable
表示图结构对精确相位乘积的辨识能力，不代表有限误差下的精度。开头直通例
只确定非对角项，不能据任意分配的相位校准反射。

先求生成树上的代表相位并直接核验，必要时枚举闭环相位的整圈分支。
将每个相位写成两个变量之差的一半，按上述等价差分约束更新最短路径，
排除矛盾分支。compatible 提供一组经逐项核验的可行相位、复因子和预测矩阵，
不保证最小二乘最优。incompatible 区分幅值与闭环矛盾；first_conflict
如存在仅示意一个失败分支，索引从零起。超过 max_branches（默认 512，
范围 1–4096）或数值核验失败时返回 unresolved。临界情形应按有依据的测量
误差重新核验。

合成四端口反例中，两矩阵均对称、幺正且各项功率均为 1/4，但内部相位相差
0.37 rad。首行与首项反射不变，要求所有相位乘积为 1，故差异不能由端口
相位解释。测试另含任意相位变化、跨 ±π 误差弧及分支预算不足。

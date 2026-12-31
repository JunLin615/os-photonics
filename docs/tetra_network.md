# Loaded terminals and detector heat / 带载端口与探测热

Use NumPy and SciPy with the installed package. See [tetra_device](tetra_device.md)
for mesh, material, thermal and terminal definitions. The example is synthetic.
安装后用下例导出完整合成输入，替换网格、材料、端口、外网和热边界后运行。
保持网格单元顺序，编号从零开始。热迭代沿用原始未松弛温差判据。

```sh
python -BI -c 'import json,os_photonics.tetra_network as t; print(json.dumps(t.example()))' > loaded.json
python -BI -m os_photonics.tetra_network < loaded.json > result.json
python -BI tests/tetra_network.py
```

## Frozen wave solve / 冻结频点

Each line in tetra_network.solve uses tetra_ports.solve parameters with mesh,
boundaries (= optical) and epsilon_r provided by the thermal iteration.
For independent use, pass those directly to tetra_ports.solve, omitting
thermal-only quantum_yield and external_cell. Each vacuum wavelength_nm
must appear once. Combine coherent source waves before calling. A single
sparse factorization per frequency and thermal iterate serves every port
and the combined field. Both thermal solvers accept scalar pairs or 3×3
matrices of complex pairs per epsilon_r table knot, consistent within each
region. Optional per-cell mu_r on each port line is temperature independent.
Use passive physical media only, without artificial absorber cells.

同频外加波先相干合并，异色平均热相加。每轮每频一次稀疏分解用于各端和合驱。
独立运行 tetra_ports.solve 需补网格、光学边界和逐体介电常数，并去掉
quantum_yield 与 external_cell。两种热迭代均允许各区温谱表用标量或
3×3 复介电张量，区内形状一致。端口逐线可另给逐体复磁导率，相对值不随温度变。
热迭代仅用物理材料，不应包含人为吸收层。

At the distributed terminals use peak exp(−iωt) currents, real xyz profiles,
one reference resistance, and complex [real,imaginary] waves in √W.
Supply incident_sqrt_W as fixed source d. Reflection Γ is optional, zero by
default. Set reflection[receiving terminal][outgoing terminal] by name.
For each external_loads row give cell and coupling[outgoing terminal].
These rows form L. The largest singular value of vertically stacked Γ and L
must be ≤1 within 1e−13. A near-singular return can amplify numerical errors.
Inspect loop_min_singular of I−ΓS, loop_error_sqrt_W and residual_W.

- b = Sa, r = Γb, a = d+r. Read fixed_sqrt_W, returned_sqrt_W,
  incident_sqrt_W and outgoing_sqrt_W for d, r, a and b respectively.
- In channels order, net_W = |a|²−|b|², source_net_W = |a|²−|r|² and
  external_net_W = |b|²−|r|². These signed entries include coherent
  interference and cross-port exchange.
- Each load absorbs |(Lb)ᵢ|² in its specified cell. external_loss_W is
  total external net power. Assign the remaining untapped_W to external_cell
  or leave it in external_unmapped_W. A negative remainder from roundoff
  stays signed in untapped_W and contributes zero mapped heat.

端口约定同原指南，复数用实虚对。按接收入端、外发端名给反射矩阵，省略取零。
固定外加波 d，随温度重算总入波 a 和外发波 b。按 channels 顺序分别列出器件、
源与外网的有符号净功，保留干涉和端间交换。每个外网吸收通道按端名给复耦合行
及受热单元，和反射矩阵共同检查无源性。余功可指定落点，否则记未映射。
舍入造成的负余功保留原值，映射热取零。检查回路最小奇异值和各项残差。

## Local DC conversion / 局部稳态转换

Without detector, all material losses become heat. With detector, set
quantum_yield per cell in [0,1] on every line. Supply **electric** loss
only as absorbed_W for standalone tetra_network.convert, together with
wavelength_nm and quantum_yield in each line and the unpacked detector
parameters. Magnetic loss remains local heat in solve. For photon energy
per charge U=hc/(qλ), the cell generation G sums yield × absorbed_W/U.
Carrier energy per charge E=carrier_J_C must not exceed U for active lines.

Each local reservoir has steady charge Q=G/(1/collection_s+1/recombination_s).
Collected current i=Q/collection_s shares one series circuit with total I=Σi,
V=I resistance_ohm. Prompt heat is electric loss less EG. Nonradiative
recombination returns EQ/recombination_s locally. Local conversion heat is
(E+bias_V−V)i, and load_cell receives VI. Reject V>E+bias_V. Positive bias
supplies power. system_residual_W compares source + bias + background against
boundary escape, unmapped external losses and thermal baths. No saturation,
diffusion, transient charge, beat heating, stability or mesh error bound.

不指定探测器时材料吸收全部当地转热。独立 convert 每线传真空波长、逐体电损耗
与量子产额，另传展开的 detector 参数。磁损耗单独就地转热。按上式扣除生成载流子
能量，非辐射复合热与转换热回到当地，共用串联电阻的热量回到 load_cell。
偏置供电，超过载流子与偏置合计可用电压则拒算。总账计外加源功、偏置及背景，
扣除边界外流、未映射余功和热浴散热。忽略饱和、扩散、瞬态储能与拍频热。
收敛不保证稳定或空间精度。

The test compares a homogeneous cube with analytic terminal equations
and checks a two-cell detector by hand. The 48-tetrahedron example gives
−9.0783 and +138.599 nW at 532 nm, 3.961 nA total current and a peak
300.178606 K. These are discrete results. Retain the spatial differences
in #1990. 解析端口与手算电荷另核，以上双色结果仅为合成网格计算。

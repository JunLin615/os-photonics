# Loaded guides and delayed feedback | 导波变质量与延迟回注

Install as for [elastic guides](hybrid_elastic.md). The following synthetic
calculation uses OS Physics 764f89b54e29fc1fdc2b8b5a288bfebc0af635ec.
Run outside both repositories. The same input as JSON on stdin works with
`python -I -m os_photonics.hybrid_flow`.

依弹性导波说明安装。以下合成例可在两仓外运行，也可用上述模块从标准输入读同一 JSON。

~~~python
from os_photonics import hybrid_flow
run = hybrid_flow.solve(**hybrid_flow.example())
print(run["status"])
for s in run["steps"]:
    print(s["time_s"], s["flight"], s.get("ledger"))
~~~

- mass_kg is dry plane mass. Add density_kg_m3 times transported reference
  volume. Carry momentum and kinetic energy with the same overlap matrix
  as heat. Each species enters with inlet_m_s in bench xyz. Equilibrate with
  its new plane including dry mass and pay the inelastic loss to that plane
  as a common temperature rise. The mechanical motion precedes this mixing.
  For each original guided section the reference-volume fractions averaged
  over its cold axial overlap and the whole transverse grid mix delta_n
  additively into the core and photo_scale multiplicatively into its
  wavelength dependent tensor. Recompute the strained modal problem.
  This is an effective medium with given elastic stiffness.
- mass_kg 为每层干质量，按各材料密度和迁入参考体积加载。动量和动能与热量共用
  重叠算子，入口速度按台架三轴给定。先运动再与干质量完全混合，损耗按层等温升返热。
  原导波段按冷态轴向覆盖、全横截面参考体积平均配比，折射率加混合增量，光弹张量
  乘混合尺度，再解应变模态。等效介质，弹性刚度给定。

friction supplies one coefficient per stop. With block relative transverse
midpoint velocity v and Simpson normal load N the traction is
−μNv/√(v²+slip_m_s²). It enters the same nonlinear momentum solve as
the opening and closing P1 contact. Work heats the adjoining two planes
by node loads with out-of-window loss separate. No static stick regime.
Each step retains the earlier contact potential and remeshing work audit.

各止挡按分块中点相对切向速度和辛普森平均正压力施加上述光滑摩擦力，与开闭接触
联立解动量。摩擦热按节点力分到相邻两层，窗外单列。无静摩擦，保留接触势和重划功核对。

delay_s is the round trip on the uniform grid. Fractional delays return
unresolved_delay. A packet carries native H traces and exp(−iωt) outgoing
power waves in √W at the moving exterior planes. The complex reflection
includes carrier phase. At arrival, project directly from launch onto the
new basis, retaining the unmatched and excluded energy. A driven complex
modulation [real,imag] multiplies the reflected wave before coherent
addition. Work equals reflected energy times (|modulation|²−1).
The source also supplies the interference cross term. No moving-boundary
frequency conversion or electromagnetic storage inside a frozen scatterer.
The endpoint previews arrivals without consuming them. pending includes
that instant. flight balances full absorption, while the mechanical and
thermal ledger uses covered heat only. Their summed residual assumes
the rest of absorption is exported. Refine the time grid and modal order
separately. See tests/hybrid_flow.py for independent mixing and wave checks.

delay_s 为等步长网格上的往返时间，非整步未决。队列存移动外端面的原生 H 基与
√W 出射复波，反射含载波相位。到达时从发射基直接投影至新基，保留失配和排除能量。
反射波乘外驱复调制实虚对再相干相加，调制功按上述能量增量计算，干涉交叉项归源。
不含运动边界变频或冻结散射体内部电磁储能。末端只预览，pending 包含该刻到达。
光账计全部吸收，热力账只计映射热，其余吸收按输出计。时间步与模阶需分别加密。

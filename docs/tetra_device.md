# Tetrahedral devices / 贴体多材料光热器件

Use Python with NumPy and SciPy. No Node or peer engine is needed here.
All supplied data are synthetic. Build a study offline, edit JSON, then run it.

安装 Python 包及 NumPy、SciPy 即可。先导出合成输入，可修改后再离线运行。

```sh
python -I -m os_photonics.workflow --example tetra > device.json
python -I -m os_photonics.workflow < device.json > fields.json
python -I -m os_photonics --manual tetra_mesh.md
```

Replace the first step to read a local tagged ASCII Gmsh 2.2 mesh. In Python
the same APIs accept ordinary dictionaries. Labels in the file determine
material keys and exterior groups. Supply all groups on both physics calls.
The names below assume the file uses the example's labels and micrometres.
按文件体标签提供材料，各外表面组分别给电磁和导热条件。下例假设文件标签与
示例一致，原坐标为微米。也可传自建网格字典。

```python
from pathlib import Path
from os_photonics import workflow
job = workflow.example("tetra")
job["steps"][0].update(call="tetra_mesh.load",
    arguments=dict(text=Path("device.msh").read_text(),scale_nm=1000))
job["outputs"] = {"$result":["device","history"]}
print(workflow.solve(**job))
```

See [mesh](tetra_mesh.md), [Maxwell](tetra_wave.md) and [heat](tetra_heat.md)
for standalone operations. For any validated mesh, tetra_mesh.refine(mesh=mesh)
returns mesh and parent indices. Each cell splits into eight equal volumes via
shared midpoints and a shortest central diagonal. Copy densities by parent,
divide total cell W by eight. Plan memory before repeating globally.
任意已校验网格可用 tetra_mesh.refine 全局一分八，返回 mesh 和 parent。
密度按父单元复制，单元总功率除八，注意内存。无局部自适应或曲面恢复。

## Local response / 局部反馈

tetra_device.solve takes the second step's arguments after mesh substitution.
Each region has a source string, constant thermal conductivity and a passive
epsilon_r[temperature index][vacuum wavelength index], each sample a complex pair or a 3×3 tensor of pairs with consistent shape per region.
Interpolation is bilinear in K and nm on strictly increasing axes. A singleton
axis supports only that value. Cell means outside the table raise ValueError.
Supply peak xyz complex pairs in A/m² per named region (others zero) or one
vector per cell via current_A_m2. Equal vacuum wavelengths add coherently.
Distinct wavelengths add time-averaged heat, neglecting beats. The current
defines the phase for exp(−iωt). All absorption thermalizes, spread uniformly
within each tetrahedron, plus optional nonnegative background_W per cell.

材料表按温度、真空波长、实虚分量排列，双线性插值，单点轴仅支持该值，
单元均温越界拒算。各区温谱节点统一给复标量或三阶方阵实虚对，标明来源及恒定导热参数。按区给外加峰值复电流密度，
未列区取零，也可逐单元给三分量。相同波长相干叠加，异色仅加平均热。
按外加电流定相。全部吸收按单元均匀转热，可叠加逐单元背景功率 W。

initial_K is a scalar or cell vector. Relaxation (0,1] mixes old and solved
cell means. Only a maximum **unrelaxed** absolute change within tolerance_K
gives converged. At max_iterations unresolved retains the last input optical
temperatures, fields, cell heat, corresponding thermal solve and history.
Inspect the inner status even if the workflow completed. No stability,
uniqueness, mesh error or open-space guarantee follows. Temperature is
sampled at cell means even if a vertex is hotter.
可按全体或逐单元给初温。按未松弛最大均温差判定，超次数保留末次光学输入
温度与对应热响应。须查内层状态。节点峰值可能超过均温。收敛不保证稳定性、
唯一性、网格精度或开放边界精度。

## Frozen distributed terminals / 冻结分布式端子

```python
from os_photonics import workflow, tetra_ports, tetra_mesh
job = workflow.example("tetra")
mesh = tetra_mesh.box(**job["steps"][0]["arguments"])
line = workflow.solve(**job)["results"]["lines"][0]
profiles = {n:[[1e14,0,0] if label == n else [0,0,0] for label in mesh["regions"]]
            for n in ("base","film")}
ports = tetra_ports.solve(mesh=mesh, wavelength_nm=line["wavelength_nm"],
    epsilon_r=line["epsilon_r"], boundaries=job["steps"][1]["arguments"]["optical"],
    profiles_m2_inv=profiles, reference_ohm=50,
    incident_sqrt_W=dict(base=[.001,0],film=[0,.002]))
print(ports["S"], ports["net_W"], ports["residual_W"])
```

Each real xyz profile p in m⁻² defines J=p I and V=−∫p·E dV. For common
positive R, peak I=√(2/R)(a−b), V=√(2R)(a+b), b=Sa. Rows and columns follow
channels. Complex pairs use the same convention as the field solve, waves
refer to the distributed terminals. The model solves one column per port and
one direct combined field for comparison with the signed sum of |a|²−|b|².
The drive result can be supplied to tetra_device.solve as a fixed current.
Changing temperature then requires recomputing S to retain the same incoming
waves. These are generalized circuit terminals, without propagating-mode
extraction or de-embedding.
实向量分布同时定义电流和共轭功率电压，统一正实参考电阻，复波单位为
√W，行列顺序见 channels。逐端求解后合驱复算，各端净功率可为负。
输出 drive 可当固定电流回用。若要固定入射波，热态须重算散射矩阵。
分布式电路端子不代表传播本征模，未去嵌。

Run tests/tetra_device.py and examples/tetra_refine.py after installation.
The latter subdivides each original axis interval into 1, 2, 3 pieces.
Absorption is 163.94, 187.60, 194.26 nW. The grid difference remains material
even with iteration error below 3e−10 K. See #1990.
安装后用上述脚本核对解析输入及网格差。固定点残差很小仍有明显空间误差。

For fixed source waves use [loaded feedback](tetra_network.md).
See [sweep files](tetra_store.md) for detached cell and point reads.
固定入波热迭代及按需读场见上述指南。安装后可直接生成带载和导波输入。

~~~sh
python -I -m os_photonics.workflow --example tetra_network | python -I -m os_photonics.workflow
python -I -m os_photonics.workflow --example tetra_guide | python -I -m os_photonics.workflow
~~~

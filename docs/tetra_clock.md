# Loaded detector histories / 贴体探测器跨步联算

Install with NumPy and SciPy. From a clean directory run the synthetic two-line example.
在空目录用安装包复算合成双色照明、关光和余热。文件仅写入指定的本地路径。

```sh
python -I -m os_photonics.tetra_clock --example > job.json
python -I -m os_photonics.tetra_clock < job.json
python -I - <<'PY'
import json, shutil
from os_photonics import tetra_clock, tetra_clock_reader
job = json.load(open('job.json'))
print(tetra_clock.solve(**job, filename='history.db', stop_at=2)['status'])
print(tetra_clock.solve(**job, filename='history.db', resume=True)['summary'])
shutil.copyfile(tetra_clock_reader.__file__, 'reader.py')
PY
echo '{"step":2,"cells":[12,4],"nodes":[1]}' | python -IS reader.py history.db
```

Give a [loaded network](tetra_network.md) with detector and uniform initial_K.
Use strictly increasing times_s and one nonnegative amplitude_scale per interval,
multiplying all fixed complex source waves (power scales quadratically).
The returns are solved again on every thermal iterate. Optical fields are
quasistatic peak exp(−iωt), per line, with no inter-line beats. Give positive
capacity_J_K as total heat capacity per tetrahedron, distributed equally to
its vertices, and positive capacitance_F across the shared load resistor.
Start with zero excess carrier charge and voltage. No diffusion or saturation.

沿用端口热网的网格、材料、光学与热边界。初温均匀，初始过剩电荷和电压为零。
任意递增秒轴，每段给一个非负场幅倍率，所有谱线共用，功率按平方变化。每轮保持
该段外加复源不变，重算回返。逐线准静态峰值场，不含拍频、扩散和饱和。
每体总热容 J/K 四节点均分，负载并联电容 F。单独调用 tetra_heat.solve 时
同时给 previous_K 节点温度、capacity_J_K 和 dt_s 即为隐式单步，支持全绝热。

For interval length h, backward Euler uses endpoint generation G (A) and
charge Q per cell, total collected current I and voltage V.

    ΔQ/h = G − Q/τcollection − Q/τrecombination
    I = Σ Q/τcollection
    C ΔV/h = I − V/R
    M ΔT/h + K T = heat + ambient load

Recombination and conversion heat stay local. V²/R goes to load_cell.
The system balance subtracts bath, escape, unmapped external power integrated
over h, changes in thermal, carrier and capacitor energy, and implicit_loss_J
from source, bias and background energy. The last loss C(ΔV)²/2 follows from
endpoint work V C ΔV. It is time discretization error, never deposited as heat.
Compare separate clock refinements even when the residual is tiny.

按段末值隐式求解，复合与转换热留在原体，电阻热送至指定体。源、偏置和背景
输入扣除外逸、未映射、热浴及三项储能变化，另列电容端点功产生的数值耗散，
不当作实热。非线性迭代未收敛返回 unresolved 并保留前一步，不写入失败步。
步内平衡不代表时间精度。合成例与绝热解析对照见 tests/tetra_clock.py。

Archive only trusted files, one writer. Each converged step commits atomically.
Resume requires identical JSON data including key order and the same solver
environment. Keep the installation separately. No automatic binary provenance
check. Read one-based step ends and zero-based cell/node windows, optionally
include_job for the original mesh and drives. Fields are centroid complex pairs
in lab xyz at optical_K, which can differ from final cell_K by iteration tolerance.
The reader verifies only requested rows against local digests. This catches
accidental damage, not malicious edits. One complete step must fit in memory.

单写者，每个收敛步独立提交，续算需相同安装与相同输入含键序，不自动核对软件。
步号从一开始，体和节点从零开始，include_job 可取原网格。体重心电磁场为实验室
xyz 实虚对，求场温度与最终体温可相差迭代容差。只核所读行的本地校验值，
需可信文件和完整单步内存。未保存全边自由度，不可据此还原体内任意点。

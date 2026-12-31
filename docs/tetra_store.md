# Tetrahedral sweep files / 四面体工程场档

Use a trusted directory and new filenames. See [loaded feedback](tetra_network.md),
[end modes](tetra_guide.md) and [exterior fields](tetra_radiation.md).
逐频冻结材料，另见上述带载反馈、截面模态与外场。使用可信本地目录和新文件名。
原始网格、材料与驱动可能涉及私有设计，请妥善留存，档内仅保存规范化输入。

~~~python
import json
from os_photonics import tetra_mesh
mesh = tetra_mesh.box(axes_nm=[[0,110,180],[0,90],[0,75]],regions=[[["glass"]],[["end"]]])
with open("mesh.json","x") as output:
    json.dump(mesh,output)
with open("lines.jsonl","x") as stream:
    for wavelength in (532,640):
        line = dict(wavelength_nm=wavelength,epsilon_r=dict(glass=[2,.1],end=[1,.3]),
                    absorber_regions=["end"],boundaries=dict.fromkeys(mesh["boundaries"],1),
                    current_A_m2=dict(glass=[[1e9,0],[0,0],[0,0]],end=[[0,0]]*3))
        print(json.dumps(line),file=stream)
~~~

~~~sh
python -I -m os_photonics.tetra_store write run.zip mesh.json --page-size 3 --source "synthetic, mesh unresolved" < lines.jsonl
python -I -m os_photonics.tetra_store replay run.zip 0
python -I -m os_photonics.tetra_reader run.zip --cells 1 4 8
echo '[[110,25,44],[-1,0,0]]' | python -IS os_photonics/tetra_reader.py run.zip --probe 0 --tolerance 1e-12
python -IS os_photonics/tetra_reader.py run.zip --audit 1 0 12
~~~

The last two commands need just the copied reader script and Python.
For ASCII Gmsh 2.2 replace mesh.json by device.msh and add --scale-nm 1000
for µm input. Supply one tetra_wave.solve argument object without mesh per
JSON line. Combine coherent drives first. For epsilon_r, mu_r and current_A_m2
either use cell order or map every material region to its value. Peak xyz
pairs use exp(−iωt) at a common time origin, vacuum nm. Python tetra_store.write
accepts an iterable of the same objects. Use NumPy and SciPy for solving.
Read summary without flags. Indices start at zero, stop excluded.
Probe returns every cell trace with barycentric weights ≥ −tolerance,
including shared faces and empty lists outside. Tolerance is dimensionless
and can admit extrapolation. E uses Whitney edge functions, H is cell constant,
flux is Re(E×H*)/2. Audit uses centroid E, curl E from H, midpoint edge
integrals and a symmetric four-point degree-two volume rule. Source work
excludes incident boundary waves. These checks cannot establish mesh accuracy.

后两条只需复制读档脚本和标准库。可改读 Gmsh 2.2 ASCII，微米坐标加
--scale-nm 1000。每行给除 mesh 外的一次求解输入，按单元顺序或完整区域字典
给材料及电流，同频先相干合并。真空 nm、右手 xyz、共同时间零点、峰值实虚对。
序号从零起，右端不含。探针按边元插值，保留界面两侧及域外空结果。重心权重
允许的负偏差无量纲，过大将外推。独立核算从重心电场及磁场恢复旋度，以边中点
电压和四点二次求积核验。源功仅含体电流，不能证明网格或材料准确。

## Storage and reuse / 格式与复用

In os-photonics/tetra/1 the trusted manifest.json registers ordered lines,
boundary groups, cell page bounds and SHA-256 lists. Read member key/i.json
for page i of each array, or page 0 for unpaged engine and line settings.
Use Reader.read("vertices_nm",0,4), Reader.mesh(), Reader.window(0,0,3)
inside a with block. Faces use faces/groupIndex. Cell edges follow sorted
global vertex IDs in lexicographic pair order. Line arrays use lineIndex/key,
including edge_V on global edges. Only requested members are verified.
Missing manifest means incomplete. Keep the matching commit. Exact replay
compares one frequency including diagnostics, separately reporting runtime
changes. Hashes detect accidental changes only. Budget memory for the
directory, index, mesh and one solve when writing, and selected data plus
touched pages when reading. Probe scans page bounds and tests all cells of
candidate pages. Use modest point lists.

Use tetra_store.heat("run.zip",weights=[1,0.5]) as mesh and absorbed_W
arguments to tetra_heat.solve. Power weights assume distinct incoherent
lines and local thermalization of physical absorption. Artificial absorbers
contribute zero heat. Thermal conduction still uses the supplied full mesh.
See tests/tetra_store.py for a complete installed check.

清单登记分组、页包围盒及各页摘要。只验所读页，摘要不认证来源。无清单的中断档
不可用。求解仍需完整单频内存，读窗需目录、清单、选区和涉及的页。逐频精确复算
与环境差异分报。heat 按异频非相干功率权重合成逐单元热源，人工层吸热不送热，
全网格仍参与导热。光热参数不随重配重新求解。

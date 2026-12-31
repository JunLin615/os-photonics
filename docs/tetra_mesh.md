# Tetrahedral material domains / 四面体材料域

With the package installed, build a nonuniform grid or import a conforming
unstructured mesh. Only the standard library is needed for this step.
安装后用标准库即可生成非均匀网格或导入贴体四面体网格。

```python
from os_photonics.tetra_mesh import box, load, validate
import json
from pathlib import Path

mesh = box(axes_nm=[[-80, 0, 20], [0, 50], [0, 100]],
           regions=[[["glass"]], [["film"]]])
assert len(mesh["tetrahedra"]) == 12
restored = validate(json.loads(json.dumps(mesh)))
# For an ASCII MSH 2.2 file with coordinates in micrometres
# mesh = load(text=Path("sample.msh").read_text(encoding="utf-8"), scale_nm=1000)
```

Use right-handed xyz axes. Each strictly increasing axis gives node positions
in nm. Label every brick as regions[ix][iy][iz]. Each brick splits into six
conforming linear tetrahedra around its lowest-to-highest corner diagonal.
Cells follow xyz order with z varying fastest. Boundary names are xmin, xmax,
ymin, ymax, zmin and zmax. 右手坐标各轴按纳米严格递增。按 x、y、z 顺序为每格
指定区域名，z 最快变化，每格沿最小角至最大角的体对角线剖分成六个四面体。

## Contract / 数据约定

| Array | Meaning / 含义 |
| --- | --- |
| vertices_nm | xyz triples, nm / 顶点三坐标，纳米 |
| tetrahedra | Four zero-based vertex indices per cell / 逐格四个从零开始的顶点索引 |
| regions | One nonblank label per cell, for material lookup / 逐格非空材料区域名 |
| boundaries | Label to list of vertex triples, once per exterior triangle / 边界名对应外表面三角形索引列表，每面一次 |

validate(mesh) returns a copy in original vertex and cell order, with positive
signed cell volumes and outward triangle normals by the right-hand rule.
It checks finite distinct vertices, use of every vertex, nonzero determinants,
opposite orientations across shared faces, and complete exterior labels.
The caller must provide a conforming mesh. Face incidence alone cannot detect
all intersections, hanging nodes or ill-conditioned slivers. Mesh import gives
no optical convergence guarantee.
校验返回副本，保留顶点和单元顺序，统一为正体积及右手外法向。检查有限且不重合的顶点、
孤立点、零体积、共享面方向及完整外边界。调用方需保证网格相容，仍须另查自交、
悬挂节点、薄片病态单元及光学离散收敛。

## Import / 导入

Export [Gmsh MSH 2.2](https://gmsh.info/doc/texinfo/gmsh.html#MSH-file-format-version-2-_0028Legacy_0029)
as ASCII (2.2 0 8). Include Nodes and Elements, optionally PhysicalNames.
Supply only linear tetrahedra (4) and linear exterior triangles (2), each
with one positive physical group as its first tag. Omit internal surfaces,
points, line elements and result sections. Material interfaces follow shared
faces. Sparse node IDs are remapped in file order. Unnamed groups use decimal
tag strings. Group names must be unique within a dimension. scale_nm is the
number of nanometres per input unit, default 1. Keep the source mesh, units
and material provenance with your study.

仅收 Gmsh 2.2 文本节点、单元及可选物理名。每个线性四面体与外三角形的首标签
必须为正物理组号，省略内界面、点线和结果段。按文件顺序重编稀疏节点编号。
未命名组按十进制编号字符串引用，同维组名不可冲突。scale_nm 指一个输入单位
对应多少纳米，默认 1。复算时另存原网格、单位与材料来源。

Run `python -I tests/tetra_mesh.py` after installation for synthetic volume,
area, orientation, sparse import and rejection checks. 安装后可用合成输入核对体积、
面积、方向、稀疏编号及错误拒绝。

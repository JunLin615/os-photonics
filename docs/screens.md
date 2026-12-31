# Multiple thin screens / 多面薄屏

```python
from os_photonics import solve
case = solve({"task": "examples"})["screens"]
out = solve(case)["result"]
print(out["saved"][0]["field"], out["field"], out["diagnostics"])
```

The synthetic slit transmits one of three samples, propagates 150 nm,
advances the first sample by π/2 and propagates another 75 nm. The
intermediate first sample is (2+i)/3. Replace the grids with your own
complex field and calibrated amplitude maps.

Follow [waves](waves.md) for the periodic grid, index n, vacuum wavelength,
pitches, normalization and exp(−iωt) phase. Start at z=0 with field or
tangential ex and ey. Each step first applies one optional screen at the
current plane, then propagates forward by gap_nm (zero allowed). Omit the
screen for a bare gap. Use mask for complex scalar transmission at each
[y][x] or jones for a complex 2×2 matrix per sample acting on column
(Ex,Ey). Every complex number is [real,imaginary]. Ez is reconstructed
after each screen. No interface reflections, passivity checks, pixel
averaging or resampling. A power table alone cannot define a phase screen.

The final fields are always returned. Set save to true on selected steps to
store their exit fields in saved. Step indices start at zero and z_nm is
cumulative. Compare incident and per-gap diagnostics, vary pitch and
window and check for periodic replicas and evanescent content. Changes
in forward flux at a prescribed mask do not establish absorbed power.
For incoherent mixtures supply the same steps to [coherence](coherence.md)
with method screens, placing the fields in modes. This returns final
statistics and per-mode diagnostics. Use separate screens runs for fields.

合成例在周期网格上先过单点狭缝，传播 150 nm，再将首点相位增加 π/2，
继续传播 75 nm。首面出口首点为 (2+i)/3。沿用 waves 的单位和相位约定。
每步先乘同尺寸的复振幅 mask 或逐点作用于 (Ex,Ey) 列向量的 jones 矩阵，
再沿正 z 传播 gap_nm。允许无屏或零间距。复数按实虚排列，纵向分量由角谱重建。
save 保存该步出口场，步号从零起，坐标累计。coherence 的 screens 方法
支持多模式不相干叠加。请检查采样、周期副本和倏逝波。本模型忽略界面反射，
不校验无源性，通量差不能直接当作吸收，单靠功率表也无法确定相位。

## Patterned isotropic coatings / 图案化各向同性膜

```python
from os_photonics import solve
mat = dict(source="synthetic", samples=[[450, 2, 0], [550, 2, 0]])
pattern = dict(stacks=[[], [dict(n=mat, thickness_nm=125)]], labels=[[0, 1]])
case = dict(task="screens", field=[[[1, 0], [1, 0]]], wavelength_nm=500,
            dx_nm=200, dy_nm=200, steps=[dict(film_map=pattern, gap_nm=0)])
print(solve(case)["result"]["field"])
```

A step can use film_map in place of mask or jones. Each zero-based label
selects one [film](film.md) stack in incident order. All fronts coincide.
Shorter stacks, including empty sites, end with the same transparent host
up to the thickest stack in the list. Its depth contributes to z_nm before
the free gap. The synthetic phase check above gives i for the host path
and −1 for the half-wave layer. See diagnostics.planes[i].film_map for
padding, evaluated indices, complex transmission and local power balance.

Use only as a local normal-incidence approximation on near-axis fields with
slow lateral variation. The two-pixel algebra check cannot predict a physical
grating. Internal reflections within each stack are included. Edge coupling,
feedback between screens and diffraction within the thickness are omitted.
Use [crossed](crossed.md) for a periodic full-wave comparison.

以 film_map 替代 mask 或 jones，labels 从零编号，stacks 按入射顺序提供膜层。
各区前表面对齐，较薄处在后侧补相同透明介质至列表最大总厚度，累计 z 含该厚度。
示例空区相位因子为 i，半波层为 −1。诊断列出各区补长、折射率、复透射与功率。
仅适用于近轴、横向缓变的局部正入射近似。保留各区内部多次反射，忽略区间横向
耦合、屏间反馈与厚度内衍射。两像素代数检查不能用于真实光栅预报。

Run `python -I examples/screen_study.py new.zip` from the checkout after
installation. Four synthetic wavelengths pass through a graded coating
and a soft stop. The example ranks the final on-axis squared amplitudes,
loads just the leading case and checks its intermediate plane and replay.
This discrete comparison does not establish spectral optimality or give
absolute detector watts.

安装后在仓库运行上述命令，指定新文件名。四个合成波长分别经过厚度渐变膜
和软光阑。按末面轴上振幅模方排序，仅取回首位算例，读取中间面并复算。
离散排序不代表连续谱最优，也不能直接给出探测器瓦数。

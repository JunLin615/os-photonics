# Dispersive waveguide connection / 色散波导连接

After installation use Node.js 18+ and the Python standard library.

```sh
python -I -m os_photonics --python-example slab_path | python -I -m os_photonics.slab_path
```

The synthetic TE1 mode propagates at 1000 nm and cuts off at 1550 nm.
Every wavelength keeps the specified order, even across missing modes.
In Python pass the same example to `os_photonics.slab_path.solve`.

```python
from os_photonics.utilities import guide
from os_photonics.slab_path import solve
case = guide("slab_path")["example"]
for row in solve(**case)["samples"]:
    print(row["wavelength_nm"], row["status"], row["through"], row["group_delay_fs"])
```

Supply full thickness and length in nm, vacuum wavelengths in nm, TE
or TM and zero-based modal order. Core and cladding indices can be
constants or sourced tables as in [dispersion](dispersion.md). The
symmetric slab is lossless with real indices. The optional empirical
power attenuation coefficient in inverse metres applies after the
mode solve. For exp(−iωt) and path length L metres, the reciprocal
power-wave transmission is exp[(iβ−α/2)L]. The group delay is
n_group L/c. A material kink can leave group delay unavailable
even with a valid phase. No automatic order substitution, junction
reflection, mode conversion or propagation through an evanescent gap.

在无损对称平板上按真空波长计算指定 TE 或 TM 阶次，输入全厚、长度、
波长均用 nm。芯层与包层可用常数或带来源的折射率表。可选经验功率
衰减系数单位为每米，作用于求解后的传播，不改变模场。保留色散表
折点导致的群延迟缺失。安装例中 TE1 在 1000 nm 导引，1550 nm 截止，
不会自动换阶或填零。未计算接头反射、模式转换或倏逝通道耦合。

## Connect imported devices / 连接导入器件

From the checkout, run the following after installation.

```sh
python -I -m os_photonics.touchstone examples/touchstone/input.s2p examples/touchstone/filter.s2p < examples/touchstone/slab.json
```

This [two-port sweep](touchstone.md) uses a matched 10 µm TE0 link
between the two imported files. Replace a link's through value by
a slab object containing all slab_path inputs except wavelengths_nm.
The path is evaluated at every exact shared frequency. Read paths
for effective index, phase, group delay, cutoff margin, mode status
and warnings. The external S and driven response include multiple
returns through the link. Unavailable modes give unavailable_mode
with no external S. Unmatched file frequencies remain in uncovered.

The length follows the specified optical path. Plane coordinates
do not imply length or alignment. Match the physical mode, gauge
and port orientations independently.

两份文件间接入 10 µm 的匹配 TE0 波导。用 slab 对象替换固定 through，
各共用频点自动求传播复振幅。paths 中可查有效折射率、相位、群延迟、
截止余量和警告。级联含反复回波，缺模的频点保留 unavailable_mode，
两文件缺测的频点另列 uncovered。长度按实际路径给出，参考面坐标
不推断连接长度、模场匹配或相位基准。

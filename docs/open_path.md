# Open hybrid paths / 开放矩形导模追踪

Run after installation with Node on PATH.

```sh
python -I -m os_photonics --python-example open_path | python -I -m os_photonics.open_path
python -I tests/open_path.py
```

Use open_path.solve with strictly increasing vacuum wavelengths in nm.
Use constant positive real indices or one value per wavelength (in
path_ports.solve with model="open", order indices by **decreasing**
frequency). The straight centered core has infinite uniform cladding.
Keep [rectbound](rectbound.md) scales fixed in nm. Within Ex or Ey symmetry,
compare adjacent unit-norm transverse magnetic coefficient vectors by
absolute dot product and align signs. The returned field still carries
1 W. Below min_overlap suppress transmission, then start a fresh segment.
Missing witnesses do not establish cutoff. A high overlap cannot exclude
an unsampled crossing. This follows only the leading trial in each sector.

The matched through coefficient uses exp(iβL−αL/2), exp(−iωt),
length_nm and optional prescribed power loss alpha_power_m_inv.
No reflection or change in mode shape from loss is modeled. Interior
samples in one segment give cβ′ and β″ from a quadratic in angular
frequency. Compare spacing, degree and scale independently. In the
synthetic example group index 4.215 differs from the nondispersive
energy estimate 4.158. Neither is certified. Energy velocity in the
trial omits material dispersion even if supplied indices vary.

安装后按上例调用。矩形芯、均匀无限包层、固定 Hermite 尺度，沿真空波长
递增顺序给定实折射率或常数。接入 path_ports 的 open 时按降频排列。
同一对称扇区只追踪首个变分试探场，横向磁场重叠用于调整符号，低于自定
阈值则中断。无见证不证明截止。复振幅按瓦平方根计，另给功率衰减率，
不计算反射。仅在同段内部用角频率三点求群折射率和二阶色散，需分别
检查频距、阶数和尺度。变分储能未计材料色散，合成结果不能作为精度保证。

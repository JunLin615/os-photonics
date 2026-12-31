# Scalar open junction / 弱导开放端面

```sh
python -I -m os_photonics --python-example open_facet | python -I -m os_photonics.open_facet
python -I tests/open_facet.py
```

NumPy. At z=0 join centered lossless rectangles in infinite uniform
claddings. Supply full widths [x,y], fixed Hermite scales and vacuum
wavelength in nm. Equal core and cladding indices give a homogeneous
termination. Scalar weak guidance requires (1−n_clad²/n_core²)/2 ≤ 0.05
on both sides. Use similar claddings and check polarization errors
independently. Only the even-even sector is represented.

Project n²+∇²/k₀² on products of whole-line Hermite functions of orders
0,2,…,2(terms−1) per axis. Integrate derivatives exactly and core
overlaps by 80-point Gauss quadrature per axis. Take the positive real
or positive imaginary square root B of this matrix for propagation or
decay away from the interface. Continuity of field and axial derivative
gives (B_left+B_right)u=2 B_in u_in for each drive. Normalize scalar
power by Re〈u,Bu〉 in W. S rows are outgoing, columns incoming, in
sqrt W, exp(−iωt), largest magnitude expansion coefficient positive.
Repeated eigenvalues can rotate the port basis.

Only trials above the respective cladding light line enter S.
drives includes both sides for each unit incident port. Radiation is
summed power of propagating continuum approximants. Evanescent trace
norms are squared scalar field coefficients without a flux weight.
No conducting enclosure is used. Compare terms−2, terms and 25% wider
functions. A changing port count prevents direct matrix comparison.
No guided trial does not establish absence. Balance checks the projected
equations only. This scalar S cannot directly connect to vector open_path.
The synthetic left drive gives 0.00996 W right radiation at seven terms,
0.01032 W at twelve. No absorption or far-field angular density is inferred.

两侧无限均匀包层，矩形芯居中，宽高与尺度均用 nm。仅求弱导标量双偶扇区，
折射率相等可作均匀出射端。全实轴 Hermite 展开，在零面连续匹配场与轴向
导数。端口按左右、有效折射率降序排列，矩阵行出列入。单位入射瓦下分列
导模、辐射连续谱离散近似和倏逝迹范数。无金属壁，功率平衡不能证明辐射
收敛。需分别比较阶数与尺度，端口数改变时勿逐项比较。不能与矢量导模
直接级联。未覆盖偏振转换、非对称端面和三维矢量辐射。

Without NumPy the API and CLI return missing_dependency.
未安装 NumPy 时仅报告缺少依赖，不返回计算值。

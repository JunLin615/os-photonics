# Vector end sections / 贴体端面矢量模

Install OS Photonics with NumPy and SciPy. Run in a fresh directory.
The CLI accepts the same JSON as modes. The example is synthetic.
安装本包、NumPy 和 SciPy 后在空目录执行。命令行接收 modes 的参数，样例为合成输入。

~~~sh
python -BI -m os_photonics.tetra_vector --example > section.json
python -BI -m os_photonics.tetra_vector < section.json
~~~

~~~python
from os_photonics import tetra_vector as tv
b = tv.modes(**tv.example())
field = tv.synthesize(basis=b, forward_sqrt_W=[[1,0],[0,0]],
                      backward_sqrt_W=[[0,0],[0,.5]], dz_nm=719)
print(tv.project(field=field, basis=b))
~~~

Use a [tetrahedral mesh](tetra_device.md) with a named horizontal exterior
boundary as in [scalar sections](tetra_guide.md). Supply frequency_Hz and
positive real isotropic index n by region. The cross section extends uniformly
in z, with perfect electric conductor walls on its rim and holes, μr=1.
Coordinates use bench x,y,z in nm. Both end groups use +z as forward.
The phasor convention is exp(iβΔz−i2πft) from the selected face at t=0.
modes returns up to count modes in descending neff above min_neff (default 0).
Nonreal squared indices outside a relative-plus-absolute 1e−10 imaginary
tolerance are reported separately and excluded. Resolve near-cutoff roots,
mode counts and degeneracies by refinement before assigning channels.

使用贴体网格的常 z 外表组，逐区指定正实各向同性折射率 n。截面沿 z 均匀延伸，
外缘和孔边为理想导体，非磁。台架坐标以 nm 计，两端均取 +z 为正向，时间与相位
参考如上。按有效折射率降序，取严格大于 min_neff 的前 count 个模。超出虚部容差的
非实有效折射率平方值见 nonreal_neff_squared，不参与投影。截止附近、模数与简并均需加密确认。

In coordinates scaled by vacuum wavenumber k, t represents transverse
electric Whitney edges oriented by increasing vertex id. Eliminate the P1
nodal longitudinal field Ez = −i D t/b, b = β/k, by weak divergence.
With vector mass M, scalar mass S, edge-gradient pairing G, curl Gram K
and subscript ε denoting n² weighting, D = Sε⁻¹ Gεᵀ. Solve
(Mε − K − G D)t = b² M t. Reconstruct H from curl E/(iωμ₀).
A largest edge coefficient sets the phase. Modes within 1e−10 in b are
orthogonalized in the flux metric. Save the basis with your amplitudes
since mesh or solver changes can rotate degenerate channels.

用真空波数缩放坐标。横向电场用全局顶点序定向的 Whitney 边元，纵向用一次节点元，
按弱散度消元。上式 M、S 为矢量与标量质量阵，G 为边基与节点梯度配对，K 为旋度
内积，ε 下标表示折射率平方加权。由法拉第定律还原磁场。最大边系数定相，近简并
按通量正交化。换网格或数值库可能改变简并基，复振幅应与原基一同保存。

E_V_m and H_A_m are peak phasors at 1 W forward power, indexed by
triangle, local corner in triangle order, xyz, mode, [real,imag].
synthesize combines complex √W amplitudes with opposite phase advances
over signed dz_nm. Reverse waves flip Ez and transverse H. Its output or
an external affine field on registered triangles omits the mode axis.
project identifies the two reference planes without further propagation,
using x,y triangle intersections, zero extension and exact quadratic
integration in floating arithmetic. For mode m, a± equals the integral
of (E × Hm* ± Em* × H)·z / 4 in m². retained_net_W sums |a+|²−|a−|².
The projection compares fields and imposes no junction matching conditions.
A backward component on mismatched meshes need not be physical reflection.

峰值复场按三角形、局部顶点、xyz、模序、实虚对排列，正向归一到 1 W。synthesize
按有符号距离给两个方向施加相反相位，反向翻转纵向电场和横向磁场，输入复振幅
单位 √W。所得场或外部同频分片一次场省略模序轴。project 将两参考面重合，按 xy
异格交叠区域二次积分，外部补零，无额外传播。保留净功为两方向模功之差。没有施加
接头匹配条件，异格反向投影不能直接当作反射。

Dense eigenanalysis and quadratic face pairing suit small sections. No
open radiation, lossy modes, evanescent matching or automatic phase tracking.
Run python -BI tests/tetra_vector.py with OPENBLAS_NUM_THREADS=1.
The synthetic finite PEC slab TE value on 32×2 cells is 1.53370023
against 1.53372262 from matching a cosine to sinh in the cladding.
稠密求解及面配对限小规模。未含开放辐射、有损模、倏逝匹配或自动相位跟踪。
上述测试含均匀盒、有限平板解析对照、异格投影和独立中边功率积分。

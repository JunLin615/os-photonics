# Modal RCWA / 分层条纹本征模

With NumPy installed / 安装 NumPy 后

~~~sh
python -I -m os_photonics --python-example rcwa | python -I -m os_photonics.rcwa
python -I tests/rcwa.py
~~~

Use rcwa.solve(**arguments) or archive the same request as utility rcwa.
Give vacuum wavelength_nm, period_nm along x, layers in +z order, and
positive real incident_n and substrate_n (default air). Each layer lists
segments [width_nm, n] from −period/2 to +period/2, then applies optional
shift_nm in +x. Supply positive n or [n,k] for n+ik, k≥0 at this wavelength.
A unit plane wave travels toward +z at signed angle_deg toward +x in the
xz plane. Infinite periodic, y invariant, isotropic, nonmagnetic material.
Use exp(−iωt). Re-evaluate dispersive indices for every line.

从周期左端向右依次给出各段宽度及单频折射率，宽度之和等于周期。
整层平移不改变相位原点。沿 +z 逐层输入，外部介质透明，入射角向
+x 为正。仅限各向同性非磁性、沿 y 不变的无限周期结构，各波长另算材料。

For cutoff M, retain orders −M through M. Analytic interval integrals
give the convolution E of ε and B of 1/ε. With K diagonal in kx/k0,
the squared longitudinal indices are eigenvalues of E−K² for s and
B⁻¹(I−K E⁻¹ K) for p. Match U,V at each interface and eliminate
reflection from the exit back to the entrance using only decaying or
propagating factors. U,V are Ey,−Z0 Hx for s or Z0 Hy,Ex for p, with
unit incident U. samples request these complex Fourier coefficients
in increasing order at local_nm from the top of zero-based layer.
Layer absorption is the difference of net normalized boundary fluxes.
For a propagating order, amplitude is a power wave [real,imag] with
s=+y, p=s×direction and origin x=0 at the entrance (R) or exit (T).
Square its modulus for power fraction. The reflected p has negative Ex.

对各段解析积分得到介电常数及倒数的卷积，沿 z 作本征分解。
从出口回推反射，再前推各层复场。内部场为从负到正级次的傅里叶系数，
层号从零开始，深度相对本层上表面。层吸收为净通量差。传播级复振幅
以功率归一，反射 p 轴朝负 x，首末界面 x=0 为相位参考。

Supply two increasing harmonic cutoffs. tolerance gates the largest
complex order change, total R,T,A changes, individual layer absorption
changes and fine balance residual. This sampled check excludes internal
field convergence. Inspect conditioning near resonances or repeated
eigenvalues. Exact cutoffs can be unsupported. Dense work grows cubically
with order count per layer. Keep source and numerical settings with both
solutions. No measured data enter the example.

双截断对照不保证局部场、共振和未采样波长的精度。截止附近可能拒绝求解。
合成测试与有损平膜对照误差小于 1e−12。换算切向场后，以各自示例
对照独立 harmonic 网格和 yee2d 细网格，逐级复振幅、功率及总吸收最大差
分别为 s 0.006995 / 0.011084、p 0.008711 / 0.004400。两个时域原判据
仍为 unresolved。The Yee records remain unresolved under their own tests.

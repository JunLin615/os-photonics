# Scientific camera with film ghosts · 镀膜面与科研相机鬼像

Install this package, NumPy, SciPy and OS Optics (read-only b13db29e,
Python 3.12 tested). Run the synthetic example outside the checkout.
以下为仓外合成案例，使用只读 Optics，无实测或设备操作。

```sh
python -BI -m os_photonics.space_coated --example > coated.json
python -BI -m os_photonics.space_coated < coated.json
```

Use `space_coated.solve(**space_coated.example())`. Keep the [cavity](space_cavity.md)
source, plate, units and polarization basis. Replace delay_tolerance_s by
a clock resolving every on-axis gap by at least one tick. Supply one list
in layers for each native plane in faces. Each list runs from source to
detector and holds real n, thickness_nm pairs as objects. Empty means bare.
Native source, materials, poses, apertures and observation are read through
OS Optics. Supply bare refractors plus explicit stacks. Power-only coatings
cannot specify these phases.

沿用原相机的光源、薄板、单位和偏振基。去掉 delay_tolerance_s，时步须能分辨
所有轴向间隔。原生光源、材料、位姿、孔径和观测面从 Optics 读入。按 faces
顺序为每个裸平面指定 layers 中的一组膜层，由源向探测器依次给定实折射率 n
和厚度 thickness_nm，空表为裸面。仅有功率的镀膜表无法确定相位。

* At each axial intersection evaluate the circular stop in its own displaced
  plane. Apply the axial height ramp exp(i Δkz h) to each scattering block,
  adding equal transverse wave labels coherently. Compute s and tangential p
  power waves by Fresnel recursion from both sides at a common chief Snell
  invariant. Only small slopes, propagating layers, narrow angular spread,
  transparent homogeneous media and on-axis observation. No film group delay.
* Each periodic FFT order travels with its actual longitudinal carrier and
  delay L ng/(c cos θ). A whole tick queue and unitary first-order allpass
  with a=(1−δ)/(1+δ) match the fractional delay δ at zero envelope frequency.
  Inspect segments and refine dt, pitch and window. A sharp onset can have a
  precursor and ringing. Filter storage counts towards flight_J.
* piston_nm contains steps+1 prescribed axial positions measured from the
  observation. At each tick normal incidence gives impulse (1+R)nE/c with
  R=|reflection|², projected onto the plate modes. Positive mechanical_work_J
  transfers to plate and piston. At midpoint velocity v including piston,
  reflected energy is R E(1−2nv/c), heat is (1−R) E(1−nv/c). Include midpoint
  sag and piston in optical phase. First order only, |nv/c| ≪ 1, small travel
  relative to gaps and envelope length. No shift of the envelope clock.
* pixel defines shape_yx, pitch_xy_nm, width_xy_nm and center_xy_nm relative
  to the field center. Integrate disjoint active rectangles against uniform
  subcell density, with area averaged final temperatures and independent
  [binary calibration](space_pixel.md). Charge is a diagnostic of absorbed
  energy. Null above means unresolved. Reject active pixels beyond the grid,
  unresolved energy, flight above flight_limit_J or combined stop and
  spectral rejection above crop_limit_J. Periodic wrap is not detected.

偏心斜面在本面裁圆孔，按轴向矢高相位屏叠加双向复场，采用共同主光线折射不变量、
s 与切向 p 功率波递推。仅限小倾角、窄角谱、透明均匀介质、传播层和轴上观测，
忽略膜层群延时。周期角谱各级群延时为 L ng/(c cos θ)，整数队列接一阶无损
全通滤波器，低频匹配分数步。尖脉冲可能提前响应或振铃，滤波储能计入在途。
需检查时步、节距与周期窗收敛，未检测周期绕回。

piston_nm 给 steps+1 个时刻相对于观测面的轴向位置。按法向光压冲量 (1+R)nE/c
驱动简支板，中点总速度 v 含活塞，反射与吸收分别乘 1−2nv/c、1−nv/c，
正机械功流向薄板与活塞。仅限低速一阶和远小于间距、包络长度的位移，忽略飞行
时钟变化。pixel 按行列数、横纵节距、有效宽度与中心偏移（nm）给定，按格内
均匀密度积分，末温面积平均后作独立二元阈值标定，电荷仅作诊断。above 为空
表示未决。像元越界、能量账未决、在途超限、孔径加频谱截断超限时不给读数。

## Independent spectral camera / 独立逐波长相机

For stationary vacuum-separated films install OS Photonics, NumPy and SciPy.
No OS Optics project is required. Run outside the checkout or call
`space_coated.spectrum(**space_coated.spectral_example())`.
The case has two synthetic displaced absorbing stacks and opposite circular
analyzers. No measured data or qualification.

静止真空间隔膜片只需本包、NumPy 和 SciPy。以下仓外入口处理两片偏心吸收膜、
两条独立谱线及相反旋向的圆检偏像元，均为合成数据。上方动态单色模型仍需 Optics。

```sh
python -BI -m os_photonics.space_spectrum --example > spectrum.json
python -BI -m os_photonics.space_spectrum < spectrum.json > image.json
```

* `lines` carry distinct vacuum wavelength_nm, responsivity_A_W and
  drive_sqrt_J[tick,y,x,xy,real/imag]. Power waves have squared norm in
  joules per cell per dt_s. Use exp(−iωt), +z from z=0 to sensor_z_nm.
  The centered periodic grid has pitch_nm. Each line interferes with its
  own returns. Lines add in charge with no mutual beats.
* Each face is a thin screen in vacuum. Its height in nm is z_nm +
  slope_xy · (xy − center_xy_nm). Test radius_nm in the tilted plane at
  cell centers. Supply increasing, separated faces and ≥1 tick per gap.
  Each table row matches wavelength_nm exactly. List positive thickness_nm
  on the face from left to right, with corresponding row nk pairs [n,k]
  for n+ik, k≥0. Include substrate as a layer if appropriate. The axial
  gaps exclude the physical film thickness. Assume small slopes, small
  angular spread, uniform isotropic layers, negligible transverse walk-off
  and fixed geometry. Check pixel pitch, angular range, window and clock.
* `space_spectrum.response` takes wavelength_nm, slope_xy, thickness_nm and
  nk. It solves continuity at both boundaries of every layer, using decaying
  internal exponentials. Per-layer heat is the difference in normal flux at
  its two interfaces, including the cross term from simultaneous inputs.
  Use its result plus wavelength_nm instead of nk for a precomputed row
  at that same angle and geometry. Supply complex pairs for S_sp[pol,out,in]
  and absorption_sp_layer[pol,layer,in,in], ordered s then tangential p,
  left then right ports at the stack faces. The p axis follows slope_xy
  (x at normal incidence), s is rotated +90°. The Hermitian forms Q must
  be positive semidefinite and sum to I − S†S per polarization. The caller
  must establish phase reference and provenance. Power spectra alone
  cannot populate this table.
* By default d arg(t)/dω uses a centered relative wavelength step 10⁻⁶ at
  fixed angle. Optionally supply dnk_per_nm pairs, otherwise local material
  derivatives are zero. Supply delay_sp_s explicitly for a known nonnegative
  common group delay per polarization. Each port applies half the delay
  before and after scattering with lossless fractional filters. This fits
  transmission near the carrier, assigning that delay also to reflections
  and half to heat. Separate reflection delays, broad pulses, high-Q
  resonances and negative delays require another model. Check the finite
  difference independently near transmission zeros and rapid phase changes.
* A matched stationary detector terminates the grid. Each unit Jones vector
  analyzer_xy[y,x,xy,real/imag] selects |j†E|² within its active rectangle.
  The charge uses the whole run. sensor_J includes inactive area and rejected
  polarization. layer_cell_J[layer,y,x] records accumulated heat. Set
  fields=true for arrival_sqrt_J at the detector and layer_tick_J[tick,face,layer].
  The energy balance includes film_J, sensor_J, escape_J, clipped_J,
  rejected_J (nonpropagating orders) and flight_J including filter storage.
  A missing row skips that wavelength and records missing_faces (zero based).
  All detected flags survive together and suppress the combined readout.

各谱线用真空波长、响应度和按时步、行、列、横纵分量、实虚排列的功率波输入，
模平方单位为每格每步焦耳。采用 exp(−iωt)，由零平面沿 +z 传播至静止匹配探测器。
同线回返相干，异频只累加电荷。网格中心为原点，周期边界。各面以中心偏移、
中心轴向位置、横纵斜率和面内圆半径定义。膜层自左向右，逐波长严格匹配 [n,k]，
正 k 为吸收。轴向间距不含膜厚，各间距至少一时步。仅限小倾角、窄角谱、无显著
横向走离的均匀各向同性薄片。需核对采样、时步和周期绕回。

可把 response 返回值和波长作为同角度复表。s、切向 p 顺序，p 沿斜率，正入射沿 x，
s 逆时针转九十度。双端均按左、右排序，参考面在膜堆两端。逐层热量按两界面通量差
计算，保留双侧干涉。吸收矩阵须半正定且合计 I − S†S，功率表不能推相位。
默认用相对波长步长百万分之一中心差分求透射相位对角频率的导数，可提供材料导数
或显式非负延迟。出入端各延迟一半，反射共用透射延迟，吸热延迟一半。忽略独立
反射延迟和展宽，尖锐共振、近零透射与负延迟不宜直接使用。

单位复检偏向量按像元给定，矩形有效区积分全程电荷。sensor_J 含未读区和被滤偏振。
fields 打开时另存逐步复入射场及分面逐层热量。膜内滤波储能计入在途。缺频保留原谱线
和缺失面序号，从零起算。超时、裁切、像元越界及能量未决可并存，均不输出联合读数。

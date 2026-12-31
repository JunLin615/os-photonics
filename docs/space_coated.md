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

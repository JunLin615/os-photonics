# Coherent window and sensor returns · 相机窗片与感光板相干回程

With NumPy, SciPy and read-only OS Optics (tested b13db29e), run the synthetic
example outside the installed source tree. No measurements or hardware involved.
安装上述依赖及本包后，在仓外复算合成科研相机，无实测、无硬件。

```sh
python -BI -m os_photonics.space_cavity --example > camera.json
python -BI -m os_photonics.space_cavity < camera.json
```

Use `os_photonics.space_cavity.solve(**job)`. Supply an OS Optics snapshot with
a native source, co-oriented observation and explicit ordered `faces` pairs
(component, surface). Only those interfaces participate. Centered uncoated
planes and spherical caps in transparent isotropic media use chief Fresnel
coefficients and quadratic sag. Both directions retain the source transverse
axes. Each drive bin holds y,x,polarization,[real,imag] in sqrt(J), integrated
over dt_s, common exp(−iωt) reference at launch. Optical carrier phase uses
actual segment lengths and the periodic angular spectrum. Chief group delay
rounds to nearest tick (at least one), checked per segment against
delay_tolerance_s. Inspect accumulated errors on repeated visits. No angular
delay, evanescent transport, coating dispersion or automatic path discovery.

通过上述 API 指定原生光源、同向观测面、按顺序列出的元件及面编号，仅追迹
列出的同轴透明各向同性裸折射面。平面、球冠采用主光线菲涅耳系数及二次矢高。
每步输入依次为 y、x、偏振、实虚对，单位根焦耳，双向均用源横轴，负时间指数。
周期角谱按实际长度传播，主光线群延迟取最近整数步且至少一步，逐段检查容差。
多程需检查累计时差，不含角延时、倏逝波、膜层色散与自动寻路。

At each tick combine both incident fields before launching the next waves.
The opaque sensor absorbs 1−|reflection|². Its complex reflection acquires
twice the start-of-step sag phase. Only a settled run within flight_limit_J
and the numerical energy guard yields charge (A/W times absorbed J).
Escape is just outside the first face. The queue holds energy after spectral
rejection. Gain, loss, missed returns and delay mismatch remain unresolved.
Use `space_plate` separately for calibrated thresholds and moving pixels.

每步相干合并两侧入射，感光板不透射，复反射系数乘步初挠度的双程相因子。
仅在途能量满足用户上限且能量账通过时给出吸收焦耳乘响应度所得电荷。
逃逸在首面外计，在途已扣除截断谱。增益、缺损、未追及及时差超限均显式报告。
移动像素与阈值标定另见 space_plate。

`advance` evolves a simply supported sine plate from modal displacement and
velocity (y mode then x, x fastest), using SI except pitch_nm. Each mode has
mass ρA/4 and stiffness D A |k|⁴/4. Cellwise constant excess temperature
drives a frozen thermal moment D times curvature_per_m_K times excess K.
Subtract each cell's midpoint bending work from heat, sum explicit insulated
sheet diffusion, apply implicit bath leakage. Damping leaves for a separate
reservoir. Check time, mode, pitch and periodic window convergence. Small
slope phase screen only, no Doppler work, radiation pressure or full
thermoelastic constitutive law.

独立 advance 以简支正弦模态位移和速度推进（x 快变，除节距外用 SI）。
每模态质量 ρA/4、刚度 D A |k|⁴/4。按格积分步初温差驱动的热弯矩，
中点法推进并从热账逐格扣除机械功。绝热边缘显式横向导热，隐式浴漏热，
阻尼耗散另列。需收敛检查时步、模数、节距和周期窗。小斜率相位屏，
不含多普勒功、光压及完整热弹本构。

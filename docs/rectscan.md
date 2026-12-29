# Balanced aperture spectrometer / 开口耦合平衡干涉光谱仪

```js
const rectscan=require('./os_photonics/rectscan.cjs');
const grid=x=>Array.from({length:3},()=>Array(12).fill([x*1e-6,0]));
const input={wavelength_nm:1000,box_nm:[750,400],n_exterior:1,polarization:'Ey',
  instrument:{length_nm:180,guide:{core_nm:[360,180],n_core:2.25,n_clad:1.35}},
  guide:{core_nm:[450,200],n_core:1.8,n_clad:1.2},
  receive:{na:0.9,uncertainty:{phase_rad:0.05,rotation_rad:0.1},ex:grid(0),ey:grid(1)}};
const scan={...input,bandwidth_THz:8,lead_nm:12000,plane_shift_nm:3500,
  reference_sqrt_W:[1.5e-6,0],delays_fs:[0,75,200]};
const r=rectscan(scan);
console.log(r.scan.map(q=>[q.delay_fs,q.balanced_W,q.visibility,q.direct.balanced_W]));
```

## English

Use a [rectopen](rectopen.md) hybrid guide, reciprocal receive pupil and
instrument junction. The aperture is at z=0. A detector selects only the
leading instrument mode after an extra lead_nm along −z, terminated without
further reflection. plane_shift_nm (0 to lead_nm, default 0) advances the
reporting plane into this lead. A positive shift s multiplies the received
wave by exp(+i β s). The remaining lead is shortened by exactly s. Node
outputs show both planes' complex waves in √W. Undo the reference shift
before interpolating the response. A physical change of lead_nm changes
the detector phase and generally the fringe.

The source and reference spectra are flat per frequency across bandwidth_THz
centered at the vacuum carrier (fractional bandwidth 1e−10 to 0.2).
Keep materials, angular pixels and their complex amplitudes fixed. The
receive amplitudes are band-integrated √(W/sr). reference_sqrt_W is the
complex reference wave in the same mode and phase convention, before a
delay from delays_fs. Assume common coherent illumination at each frequency,
a slow square-law detector and an ideal equal-weight sum/difference combiner.
No noise, detector efficiency, material dispersion or electronic gain is
applied. Use even intervals 4–16, default 4. Up to 1024 delays reuse the
same guide solves.

For exp(−iωt), integrate the complex junction wave A times the conjugate
reference R* times exp(i(β lead_nm − ω delay)). This gives cross_W.
The two detector powers are half the summed arm powers ± Re(cross_W).
balanced_W is their difference. Visibility is the modulation under a
common frequency-independent phase scan, 2|cross_W| divided by total power.

On each frequency interval the complex A and unwrapped lead phase are
interpolated linearly. Integrate their interference analytically using
sinc and its derivative and integrate |A|² as a quadratic. This handles
many reference delay cycles. Rapid variation in A itself may be missed.
Compare the midpoint errors, frequency against every second node and
basis against one lower harmonic order (including the changed β).
sampling_warning checks only the selected intermediate mode's round-trip
step exceeding π. Missing higher-mode resonances and branch changes near
cutoff remain possible. direct suppresses internal round trips.

In the synthetic example visibility at 0, 75 and 200 fs is approximately
0.4904, 0.9998 and 0.0106. At 75 fs, balanced power is +0.50147 pW.
The change from coarser frequency sampling is −0.000087 pW. The harmonic
order change is +1.116 pW, so even the sign remains sensitive despite
large visibility. Run node tests/rectscan.cjs for independent midpoint
integration, uniform TE10 propagation, plane translation and sinc nulls.

## 中文

采用 rectopen 的非均匀芯层、接收入瞳和仪器接口。开口位于 z=0，接口后沿
−z 延伸 lead_nm 到只接收首模的无反射探测端。plane_shift_nm 在 0 和 lead_nm
之间，只改变报告参考面。向传播方向平移 s 增加 βs 相位，剩余距离相应缩短。
插值前撤销这一参考相位。实际改变 lead_nm 则改变探测端相位和干涉输出。

光源和参考臂在指定频带内按频率等功率密度，材料与入瞳矢量取常数。
receive 的角功率振幅按全频带归一。参考臂为同模复振幅 reference_sqrt_W，
扫描 delays_fs 中各延时。各频点两臂相干，慢探测器累加强度。假定理想等权
和差合束，无噪声、材料色散或额外仪器反射。intervals 为 4 至 16 的偶数，
最多 1024 个延时共用一组频域解。

对接口复振幅和未绕回的引线相位做分段线性插值，以 sinc 及导数解析积分交叉项，
信号功率按二次式积分。balanced_W 是两路之差，可见度对应整体调相时的调制度。
direct 去除开口与仪器接口间往返。frequency 和 basis 分别对照频点减半与谐波
降低一阶。sampling_warning 仅检查中间段首模往返相位步长，不保证排除高阶模
窄共振、截止附近的分支变化或采样遗漏。

合成例在 75 fs 处可见度约 0.9998，平衡读数 +0.50147 pW。频率加密变化
−0.000087 pW，谐波加阶却改变 +1.116 pW，连读数正负仍对离散敏感。

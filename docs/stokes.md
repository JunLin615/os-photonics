# Partially polarized incidence / 部分偏振入射

```json
{"task":"stokes","wavelength_nm":600,"angle_deg":0,"substrate_n":1,
 "layers":[{"axis":[1,1,0],"n_o":1,"n_e":2,"thickness_nm":300}],
 "stokes_W":[2,0.3,-0.4,1.2]}
```

The [oblique solver](oblique.md) supplies tangential Jones coefficients in fixed x, y axes. Multiply the electric amplitudes by the square roots of the respective real optical admittances to get power waves. The input [I,Q,U,V] in W represents a coherency matrix with diagonals (I±Q)/2 and xy entry (U+iV)/2. Use these same lab axes for reflection. No reversal to a beam-following basis is applied.

A 45° half-wave plate swaps x and y in the example, yielding [2,−0.3,−0.4,−1.2] W. An evanescent exit carries zero normal power. unaccounted_W is the incident power less outgoing powers. It may include absorption and numerical error. Treat coherence between distinct angular components separately.

固定实验室 x、y 基矢，反射后不翻转坐标。按法向功率归一化，输入相干矩阵的 xy 项为 (U+iV)/2。合成半波片交换 x 和 y，因此 Q、V 反号。倏逝出射的法向功率为零。未计入出射的功率可能包含吸收与数值误差，不能直接当作热源。

## Passive exit / 有损出口

```sh
echo '{"task":"stokes","wavelength_nm":600,"angle_deg":56,"substrate_n":[3.7,0.12],"source":"synthetic","stokes_W":[1,0,0,1]}' | python -m os_photonics
```

Use the same sourced complex or dispersive exit model as
[oblique](oblique.md). At the interface use real parts of the outgoing
admittances for the two normal power weights. The transmitted Stokes
vector describes these flux amplitudes at the exit plane in the fixed
tangential basis. Its first element is the power entering the absorbing
half-space, also called substrate_W. Count it only once. Do not interpret
this as observable through-power beyond the substrate or as conventional
transverse electric polarization in an absorbing medium.

At 600 nm circular incidence on this synthetic interface gives reflected
[I,Q,U,V] ≈ [0.332582,−0.202908,−0.006928,0.263421] W.
Changing the index to 0.8+0.001i still sends 0.0282295 W into the load
even though its transparent limit gives total internal reflection.

复折射率基底在界面处按导纳实部归一化，沿用反射切向正 x 方向。
transmitted_W 的第一项与 substrate_W 是同一笔功率。透明极限下
发生全反射的角度，在弱吸收时仍可能向基底输送能量。合成示例不代表
特定硅片或实测偏振。

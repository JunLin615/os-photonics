# Partially polarized incidence / 部分偏振入射

```json
{"task":"stokes","wavelength_nm":600,"angle_deg":0,"substrate_n":1,
 "layers":[{"axis":[1,1,0],"n_o":1,"n_e":2,"thickness_nm":300}],
 "stokes_W":[2,0.3,-0.4,1.2]}
```

The [oblique solver](oblique.md) supplies tangential Jones coefficients in fixed x, y axes. Multiply the electric amplitudes by the square roots of the respective real optical admittances to get power waves. The input [I,Q,U,V] in W represents a coherency matrix with diagonals (I±Q)/2 and xy entry (U+iV)/2. Use these same lab axes for reflection. No reversal to a beam-following basis is applied.

A 45° half-wave plate swaps x and y in the example, yielding [2,−0.3,−0.4,−1.2] W. An evanescent exit carries zero normal power. unaccounted_W is the incident power less outgoing powers. It may include absorption and numerical error. Treat coherence between distinct angular components separately.

固定实验室 x、y 基矢，反射后不翻转坐标。按法向功率归一化，输入相干矩阵的 xy 项为 (U+iV)/2。合成半波片交换 x 和 y，因此 Q、V 反号。倏逝出射的法向功率为零。未计入出射的功率可能包含吸收与数值误差，不能直接当作热源。

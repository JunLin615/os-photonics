# OS Optics grating ports / 整机光栅级次

Use `from os_photonics import optics_grating` and
`optics_grating.convert(bank, side="T")` for the native
`DiffractionGratingInteraction` JSON object. Keep the trusted
[order_bank](order_bank.md) record with the export for provenance, change
on refinement and complex amplitudes. Convert with the standard library
alone. Run `python -I tests/optics_grating.py` with NumPy and
`python -I examples/optics_grating.py` also with
[OS Optics edf7a9e](https://github.com/JunLin615/os-optics/tree/edf7a9e28d51be02d736c5dc08bbd1c3da8c2996).

* Use strip RCWA, an index-one incident medium, +X grating vector, +Z incident
  propagation and a complete resolved wavelength by signed angle grid.
  For transmission (T) set the plane normal to +Z, exit index one. For
  reflection (R) use normal −Z. Each pass describes one face's outgoing
  orders, so never add their incident powers. Do not infer absorption from
  the untraced remainder.
* TE uses the s column along Y, TM the p column. No phase, polarization
  conversion, off-plane incidence or finite-aperture diffraction is encoded.
  Each table uses exact vacuum wavelengths and point angles (receiver angle
  tolerance 1e−6 degree). A zero filling a nonpropagating slot has no ray.
  Never interpolate missing responses. Inspect power_state on each branch.
* The synthetic example traces both polarizations at −12 degrees, compares
  every propagating order to the original directions and powers at 600 and
  750 nm, then checks that 670 nm has no stated order powers.

输入为可信的一维 RCWA 完整波长与角度网格。保留原表中的来源、加密误差
和复振幅。入射沿正 Z 传播，角度朝正 X 为正，入射介质折射率为一。
透射面法向正 Z，出射介质折射率为一。反射面法向负 Z。两次追迹共用
同一入射功率，未追迹的余量并非吸收。TE 对应沿 Y 的 s，TM 对应 p。
仅按点取值，整机端角度匹配允许百万分之一度差异。截止级次填零且不追迹。
表中无相位、交叉偏振、锥形入射和有限孔径衍射。示例对照合成原表中的
逐级方向与瓦数，并验证未覆盖波长的功率保持未知。

## Native absorption / 整机原生吸收

Pass `include_layer_absorption=True` to order_bank.solve for strip RCWA.
Keep the signed s,p layer flux differences at the fine harmonic cutoff.
Call `optics_grating.budgets(bank,balance_atol=1e-12)` for two native
objects under R and T and the shared node balances. The supplied fraction
tolerance tests layer nonnegativity and agreement of both order sums plus
layer absorption with incident power. Tiny negative totals within tolerance
become zero only in the native table. Old banks without layer evidence
still work with convert. Rebuild them to export absorption.

Trace R and T separately. Each trace books the **same** absorption under
ELEMENT_TRANSMISSION_LOSS. UNMODELLED_RESPONSE includes the other side
at covered points. Never add the two absorption entries. The native
grating contract supplies TE/TM power only. Keep phase unknown.
The example also covers +12°, a 37° linear mixture and the receiver sinks.
A separate flat two-film check compares direct film and grating R,T,A.

一维条纹开启逐层吸收后，用 budgets 同时生成反射和透射表，按指定
功率比例容差检查逐层非负性与双侧功率闭合。保留原始有符号结果，
仅在整机表中把容差内的负总吸收置零。两次追迹各记同一份吸收，
不可累加。覆盖点另一侧未追迹功率仍为未建模项，缺测点保持未知。
旧表可按原方式转换，导出吸收须重新求解。示例另核对正入射角一侧、
混合线偏振与功率归属。原生光栅仍不能表达交叉偏振或相位。

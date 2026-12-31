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

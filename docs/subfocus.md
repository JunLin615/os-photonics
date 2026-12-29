# Coherent line pupil above a substrate / 基底上方相干线聚焦

```json
{"task":"subfocus","source":"synthetic line pupil","device":{"wavelength_nm":532,"pitch_nm":20,"indices":[[1.3,[1.45,0.02],1.3]],"substrate_n":1.5,"gap_nm":30,"polarization":"TM"},"power_W":0.001,"length_y_m":0.00001,"pupil":[{"amplitude":[1,0],"range_deg":[-45,45]}],"focus_nm":[0,-40]}
```

Run `python -m os_photonics < request.json`. Use the same geometry,
indices, polarization and limits as [substrate2d](substrate2d.md).
Omit angle_deg and numerical controls in device. The gap is measured
from the last cell face. The dielectric interface lies at z=0 with
substrate at positive z. focus_nm gives x,z of the reference focus
in the absence of reflection and the device. The strip is invariant
along y. power_W illuminates length_y_m. Both values are required.

Specify ordered nonoverlapping forward angular bins in degrees from +z
toward +x. The complex amplitude is per radian, including any incident
apodization. Normalize A by ∫|A|² dθ = 1. Each plane wave carries
phase exp(−ik[x_f sin θ + z_f cos θ]) in the input, with k the host
wave number. For TM its electric vector is (cos θ,0,−sin θ).
Add all direct and reflected drives before solving the integral equation.
The incident angular field has integrated normal width 2π/k by Parseval,
so multiply all cross sections from this drive by k/(2π).

upper and lower each report fractions of incident power. Add the
specular background and radiated amplitudes **before** squaring.
For scattered angular amplitude iF/(4π), integrate the cross term
−Im(B* F)/(2π) in the outgoing angle with B the background amplitude.
On transmission B includes the angular Jacobian v/w in the notation of
[substrate2d](substrate2d.md). The supercritical fraction is already
in lower.scattered. It has no direct counterpart. Total interference
should cancel extinction. cells is absorbed fraction per [z][x].
generation_W_m3 assumes uniform deposition in each extruded cell.

panels (1–24, default 4) controls angular and Sommerfeld quadrature.
Double it and check changes in hemisphere totals, supercritical fraction,
cell absorption L1, flux balance and extinction closure against absolute
atol (default 1e−6). panel_phase above 2π also flags unresolved focus
translation. The check excludes spatial grid refinement, background
model errors and unobserved narrow angular features.

例中入射 1 mW，上半空间背景 29.089 μW，器件辐射 0.117 μW，
相干交叉项 −2.930 μW，合计 26.276 μW。吸收 0.330 μW。
[测试](../tests/subfocus.cjs) 包含窄瞳平面波极限、折射率匹配时
单格的解析 TE/TM 投影、奇对称 TE 瞳的中心暗点，以及瓦数与体热源换算。
每个格内的密度近似均匀，未计算三维有限长度端部效应。

## Direct thermal contact / 直接热接触

For zero gap and a fully filled device region, use
`os_photonics.support.support(calculation, substrate_cells=4, film_W_mK=1.,
substrate_W_mK=1.5, contact_m2K_W=2e-8, bath_K=300., refinement=2)`
on the complete subfocus response. Pass the returned problem to
`os_physics.solve` as in [support_heat.py](../examples/support_heat.py).
The [exchange workflow](../.github/workflows/exchange.yml) pins Physics.

The bench origin used for the optical phase is at the interface center.
The thermal grid starts at the minimum corner. x runs fastest and z
increases into the substrate. substrate_cells counts original pitch
lengths. refinement subdivides x and z only. The optical source is
constant within each original cell. The transparent substrate is optically
semi-infinite but thermally terminated at a finite z+ face. All other
faces are insulated. Assign homogeneous thermal properties to each side
separately. The caller must establish these assumptions independently.
A void encoded as an optical index is not a thermal interface here.

At area A, total power P gives a mean interface jump P R/A, with
area-specific contact resistance R in m² K/W. The predicted mean front
rise adds the backing drop P d/(A k_sub) and Σ P_i h_i/(A k_film) for
each optical row's center distance h_i from contact. The returned
contact_index is the first substrate cell in the flattened grid.

`python examples/support_heat.py` 独立改变光学格距、热网格和接触热阻。
光学覆盖区为 60 × 40 nm，沿 y 延伸 10 μm，基底热厚 80 nm。
吸收区宽 20 nm。接触两侧格心温差还包括半格导热温降，不能直接当成
接触温跃。前表面均温的独立解析对照不保证最高格心温升已经收敛。

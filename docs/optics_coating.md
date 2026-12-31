# OS Optics power tables / 整机原生膜表

~~~sh
python -I -m os_photonics --python-example optics_coating | python -I -m os_photonics.optics_coating
python -I tests/optics_coating.py
# Optional receiver, Python 3.11+ with OS Optics installed
python -I examples/optics_splitter.py
~~~

Call `os_photonics.optics_coating.solve(**case)`. Give a source note, uppercase
coating_id, OS Optics kind (e.g. ANTI_REFLECTION, DIELECTRIC_HIGH_REFLECTOR,
BEAMSPLITTER, BANDPASS), and a [film](film.md) stack with layers in incidence
order, substrate_n and optionally incident_n. Set increasing wavelength_nm
(vacuum) and aoi_deg (unsigned angle in the incident medium), at least two
per axis and up to 65536 pairs. No measured data are inferred.

Keep the complete result with the recipe. Compare direct s,p R,T to bilinear
power interpolation at all nodes, edge midpoints and cell centres. The larger
power can be rounded down to keep exact decimal R+T at most one for roundoff
overshoots up to 1e-12. Inspect worst per channel and max_abs_balance. If any
sample difference exceeds power_atol (absolute fraction), both exports stay
null. Refine around failures and check separate wavelengths. Midpoints can miss
narrow features, so sampled_pass gives no uniform guarantee.

For OS Optics [edf7a9e](https://github.com/JunLin615/os-optics/tree/edf7a9e28d51be02d736c5dc08bbd1c3da8c2996)
use project_coating as a declared PublicCoatingV1 or engine_coating as a
TabulatedCoating. Match both media and the front face. Use only single-pass
power paths. Neither export supplies phase or delay. Defaults in the receiving
engine cannot predict this film's interference or subsequent polarization
mixing. Treat COATING_OUT_OF_RANGE as uncovered even where tracing continues.
The synthetic example checks both models, then traces both splitter paths for
1 mW at 45 degrees in air with OS Optics. Compare 532 nm to direct film, then
526 nm between nodes. Both polarizations at 550 nm are outside the table.

无需安装整机引擎即可离线导出。膜系从入射侧排列，波长用真空 nm，入射角用
入射介质中的非负度数。保存原始配方与来源。每轴至少两个严格递增节点，
总共至多 65536 对。节点、边中点和单元中心逐一核对 s、p 功率双线性插值，
误差超出给定绝对比例就保留未决。最大通道可能为消除舍入导致的无源性
超差而下调，须看各通道误差和能量残差。窄带峰谷需另行加密和留出验证。

project_coating 用于原生项目声明，engine_coating 用于底层追迹。仅限
正向一次通过的功率，须匹配两侧介质。无相位或延迟，不能用整机默认相位
推断干涉和后续偏振混合。越界追迹可能保持边界值，须另列未覆盖。
上例为合成分光器，使用原生双支路追迹核对节点、插值和越界。

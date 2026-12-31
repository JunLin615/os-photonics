# Independent phase records / 独立相位记录

After installation with Node, run

    python -I -m os_photonics.supplier_phase --example | python -I -m os_photonics.supplier_phase

Use supplier_phase.records(**supplier_phase.example()) for the same synthetic CSV pair.
Keep both texts in the workflow request for replay. Power follows [spectra](spectra.md)
with absolute limits. The example assumes diagonal specular reflection and transmission.
For conversion, register(spectrum=..., phase=...) accepts resolved_outputs=true with
R_s, R_p, T_s and T_p intervals as in supplier_receiver. Each resolved input needs a
unique row without common_scale. Minima reserve passive headroom. The diagonal reader
uses beam for passive constraints including mean records. Only explicitly supplied
polarized channels enter the table. An unpolarized average cannot define a field.

安装 Node 后可按上例生成两份合成 CSV。功率使用硬误差，默认同偏振镜面通道。
偏振转换须按 supplier_receiver 给出分偏振功率区间，每个输入一行，不含共同
倍率。对角情形保留均值约束，只有明列的偏振通道才参与配对。请另存原文和标定。

Both datasets name source, kind, instrument, specimen, side, basis (including signs)
and target planes. Use distinct observations and the same illuminated footprint and
conditions. The caller verifies independence and metadata. Match vacuum nm, signed
degrees, incident s/p, outgoing s/p and R/T exactly. Phase is in radians, error_rad
is an absolute half-width including calibration. Reverse the sign for +iwt and
subtract 2π extra_opl_nm / wavelength_nm for extra optical path in the recorded
coefficient. The result uses exp(−iωt) at the named planes. Inspect unused_phase_rows
(zero-based), phase=null and the original records. No interpolation or phase inference.

两份数据须同样品、同侧、同偏振基及符号、同目标参考面。使用者核实足迹、独立性
和其他工况。按真空波长 nm、有符号角度、输入输出偏振和反透方向精确配准。
+iwt 先反号，再扣除记录额外光程相位。弧度半宽须含标定误差，未配对记录保留。

Call receive(table=table,rays=rays) with independent exposures in the table frame.
Each ray has the five channel keys plus power_W and reference_sqrt_W=[real,imag].
Use effective powers after known combiner factors and take the input phase as zero.
For signal amplitude x the readout is |reference + x exp(iφ)|². The cosine endpoints
include stationary angles and the lower power may occur at an interior x.
Unknown phase spans the full circle and absent power uses [0,1]. Sums are outer
ranges, ignoring shared constraints across exposures and floating point roundoff.
These are single-channel projections, without a joint Jones passivity test.

逐次曝光独立相加，功率按合束器系数折算，输入相位取零，参考振幅单位 √W。
缺相位取整圆，缺功率取无源全域。总范围未利用跨曝光相关性，未计舍入，
未验证整体 Jones 无源性。解析消光、缺测和转换见 tests/supplier_phase.py。

# Instrument diffraction bank / 整机衍射表

Install NumPy and Node 18+. Run from a matched checkout with a fresh filename.
安装后在对应检出目录执行，使用新文件名。

~~~sh
python -I -m os_photonics --python-example order_bank | python -I -m os_photonics.order_bank > cell.json
echo '{"lines":[{"wavelength_nm":600,"angle_deg":19,"azimuth_deg":31,"power_W":0.001,"jones":[[1,0],[0,0]]}],"axis":[0,0,1],"half_angle_deg":90}' | python -I -S os_photonics/order_meter.py cell.json
python -I tests/order_bank.py
~~~

order_bank.solve(**args) takes solver crossed or rcwa. Use the corresponding
[layered 2D pixel](crossed.md) or [1D segment](rcwa.md) geometry with
index values replaced by material names. Keep periods and layers fixed.
At each exact illumination node supply materials mapping names to n or
[n,k], real incident_n and substrate_n (default air), vacuum wavelength_nm,
angle_deg and optional azimuth_deg (zero for rcwa). No interpolation.
Keep source, material provenance and device recipe private where required.

固定周期与层结构，以材料名代替每格或每段折射率，各工况单独给材料表、
透明外介质和真空波长。入射角从 +z 起算，方位角从 +x 转向 +y。
严格匹配波长和有符号角度。导出的表含结构和材料，请保护私有配方。

Use exp(−iωt). Input s=(−sinφ,cosφ,0), p=s×direction. Each output
carries its own axes. The origin is the cell center on the first (R) or
last (T) face. Jones rows and columns are p,s power waves in [real,imag]
form. tolerance tests the combined Frobenius change across orders between
two increasing harmonics and a separate solver diagnostic (RCWA max_change
or crossed negative minimum loss magnitude if any). This does not bound
absolute errors. Retain both levels and check the actual collection cone.

order_meter.read(bank, **inputs) requires only standard Python and trusted
tables. Each line supplies a unit Jones vector and incident watts. Sum
incoherent lines and distinct orders inside a cone around a unit axis.
No mutual interference between lines or focusing optics. deficit_W
includes physical absorption and numerical error. Missing and unresolved
watts are separate and never assigned to the detector.

入射及逐级输出均按 p,s 功率波排列，反射相位参考首面，透射参考末面。
两级截断复矩阵合并差及求解器诊断分别检验，不能据此保证绝对误差。
独立脚本仅用标准库读取可信表，按单位轴与半角筛选，分列缺失与未决瓦数。
逐线非相干求和，功率缺口包括数值误差，不直接用作热源。

Without NumPy, the RCWA branch reports missing_dependency. Crossed banks
can still use Node and standard Python. 未安装 NumPy 时条纹分支报告缺依赖，
双周期分支仍可用。顶层 status 对所有节点汇总，接收时按节点判断。

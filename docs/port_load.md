# Native return paths / 原生回送光路

Install NumPy and OS Optics (tested edf7a9e) for `port_load.optics` and
`trace`. Run `python -BI tests/port_load.py` with OS Physics (e719253)
for a synthetic two-polarization 50 mm free path coupled to a hot four-channel
guide. The independent phase check uses exp(+i k L) and a prescribed swap.
No measurement or fitted overlap is implied.

Pass ordered channels, reference_planes_nm, tolerance_nm and networks.
Each line has a positive string frequency_Hz, document from
`net.model_dump(mode="json", by_alias=True)`, ordered native columns and rows,
launch (native inputs by guide outputs) and collect (guide inputs by native
outputs). Use [real, imaginary] entries, exp(-iwt), sqrt(W) waves. Include
reference propagation, orientation and mode matching in both contractions.
The v1 hash and conventions are checked. Match the rounded vacuum wavelength
within the caller's tolerance. Keep original documents for replay.

`port_receiver.feedback` accepts the result as load. For each solved check,
call `trace(network=link, outgoing=check["outgoing"], **registration)`
where registration includes channels, reference_planes_nm and tolerance_nm.
Signed power differences separate launch, native transfer and collection.
Loss may include unobserved modes and rounding. It does not establish heat.
Native T maps sources to observations. The guide closure is external.
There is no inferred reverse path, radiation return or native guide import.

在 hybrid_loop.solve 的 settings.modal_return 中给 section（从零计的芯区段）、
load_source、max_condition 和 knots。每个节点含递增的 temperature_K 和完整
load，可用上面的接口分别预计算。各步和末态由该段芯区均温驱动。
独立调用 port_load.thermal 需 knots、temperature_K、channels 和
reference_planes_nm。所有节点必须已在相同正交功率基底和参考面配准。
复矩阵按实虚部分段线性插值，保持被动性。缺频或越界不外推，端点独立可用。
不自动追踪简并模、移动端面或急变相位，需另做中间温度留出校验。
原生光路只提供由光源到观测面的复传输。发射和收集重叠须明确给出，
回路在本仓闭合。未观测功率不能直接当成吸收。上述合成联算不代表实测。

## Held loads / 负载留出

Run `python -BI tests/port_validation.py` with NumPy. Pass
`port_load.validate` the ordinary port_receiver.feedback device, drive and
max_condition, replacing load and load_source with knots, a withheld
temperature_K and two direct reports held and refined at that temperature.
Use identical port registration and a fixed device. Keep sources and settings
for both solves. Per frequency compare interpolated minus held, held minus
refined and interpolated minus refined. Signed W differences add, norms
generally do not. The test checks a geometric series for a spatial guide.
These are discrete discrepancies, without a guarantee of convergence.

温度留出点不能是表节点。保持器件、驱动和端口一致，分别回送插值、独立直算、
加密直算的负载。逐频给出算子差、出射复场差、通道功率差和两侧净功率差。
前两项有符号功率差相加得到总差，范数无此性质。缺线或近奇异则保留各路
状态。调用方负责直算来源和加密设置，差异不代表连续界或实测误差。

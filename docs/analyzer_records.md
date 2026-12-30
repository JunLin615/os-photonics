# Complementary count records / 双路检偏采集记录

Run after installation, with no network or device connection.

```sh
python -m os_photonics.analyzer_records examples/analyzer_plan.json examples/analyzer_calibration.json examples/analyzer_frames.csv
python examples/analyzer_records.py
```

```python
from os_photonics.analyzer_records import audit
from os_photonics.analyzer_state import compare

report = audit("examples/analyzer_plan.json", "examples/analyzer_calibration.json",
               "examples/analyzer_frames.csv")
if report["result"] is not None:
    assert compare(**report["request"]) == report["result"]
print(report["status"], report["issues"])
```

The example is entirely synthetic. Use a single stationary reflected beam,
one exposure duration and synchronous complementary channels on a common
clock. The total flux, normalized Stokes vector, backgrounds and channel
responses remain constant over the scan. See the [common state calculation](res2.md#one-stationary-reflected-state--稳定反射态的联合校准)
for its model and limits. A fit-only prediction of the **share** uses no
held counts. Joint compatibility then uses all readings. A compatible
joint witness is a possible explanation under these assumptions.

## Prepare the inputs / 准备输入

1. Keep a separate [calibration JSON](../examples/analyzer_calibration.json).
   Supply source, independent acquisition group names, uncertainty source,
   instrument and polarization basis. Each setting is a trace-one analyzer
   vector in normalized Q,U,V, with V=2 Im(p conj(s)) for power waves.
   The complementary channel passes the remainder. full_T and full_C
   are positive intervals of expected dark-subtracted counts in each
   channel if the entire beam were sent to it. radius_T and radius_C
   are nonnegative integer **hard** error bounds on each recorded code,
   including blocked exposures. clip_T and clip_C are the first invalid
   high codes. Cover any other clipping with the saturation flags.
   No assumption about shot noise or coverage probability is added.
2. Before inspection, retain a [plan JSON](../examples/analyzer_plan.json)
   with source, specimen, illumination and aperture, incident side,
   instrument, clock and stationary declaration. Match kind (measured
   or synthetic), instrument, basis, vacuum wavelength in nm and positive
   integer exposure duration in µs to the calibration. Pin its raw bytes
   with calibration_sha256, for example using
   `hashlib.sha256(Path("calibration.json").read_bytes()).hexdigest()`.
   Even newline conversion changes the digest. Assign each ID one
   setting and one split. Include dark rows using the reserved setting
   dark. Plan 2–8 science rows with both fit and holdout represented.
3. Preserve the original [UTF-8 CSV](../examples/analyzer_frames.csv).
   A row gives one light or blocked exposure. Keep instrument and
   settings identical to the plan. Provide unsigned integer codes T,C
   before background subtraction and unsigned trigger_ns from one
   monotone clock. Leave absent cells empty. Use synchronous=true only
   for simultaneous T,C, and sat_T=false and sat_C=false only for known
   unclipped channels. Use true for clipping and unknown for missing
   saturation information. Use stable acquisition group names for
   related exposures even if individual record IDs change.

Retain all three original files locally. The returned report contains
their raw byte digests, both JSON objects, raw parsed fields and CSV
record end lines. It can contain private data. A digest detects changes
against a retained copy. It does not authenticate the source, establish
when the plan was fixed or demonstrate calibration independence.

## Reading the audit / 读懂审计结果

An unreadable or structurally malformed input, including duplicate JSON
keys, unexpected columns or a ragged CSV, raises an error. For readable
rows, issues include affected line numbers. A missing or extra ID,
saturation, missing counts, timing fault, inconsistent settings or
calibration discrepancy blocks the comparison with status unresolved.
No exposure is silently dropped. An acquisition group cannot occur
across splits or in both calibration and raw records. Duplicate trigger
times or overlapping exposure windows block analysis even under new
IDs. The single clock model excludes overlapping integrations.
matching_readouts lists pairs with identical setting and counts across
splits. This alone does not prove reuse. Rewritten identifiers, clocks
or calibration metadata can conceal dependence.

The blocked intervals must intersect in each channel. An empty
intersection returns dark_mismatch. Otherwise pass those intersections
as shared unknown offsets, preserving correlations between exposures.
The request is directly replayable with analyzer_state.compare.
The index on each science row maps to its request position, including
the holdout indices in the result. Inspect fit_mismatch separately
from holdout_mismatch and not_excluded. Neither agreement nor disagreement
identifies a particular fault.

The synthetic dark frames give offsets 6 and 9. The fit allows a
circular analyzer share of about 0.10964–0.89036. Changing the held
pair from (136,65) to (204,11) produces a holdout mismatch while
leaving this interval and the fit witness unchanged. The example
also checks the direct count equations, a conflicting dark, altered
calibration bytes, repeated triggers and multiple concurrent defects.

本例全为合成数据。固定入射条件、收集孔径和反射态，两路同时记录。
校准文件写明独立采集组、检偏向量、满束信号区间、计数硬误差和
削顶阈值。计划文件先锁定校准文件原始字节摘要及各行分组。CSV
保留两通道未扣暗的计数，同一时钟下的触发时刻和采集组名称。
暗场、拟合、留出和校准不能复用同一采集组。换行编码变化也会影响
摘要。文件中可能含私有信息，请保留本地原件。

未知饱和、削顶、缺失、重用触发或曝光重叠时，报告原始行及问题，
不删除问题行继续求解。仅计数和设置相同可能是独立重复，单独列出
供核查。共同暗场区间为空时另报 dark_mismatch，否则将每路共同暗偏差
保留到求解。合成例改变留出计数后联合失配，拟合给出的占比预测不变。
摘要与采集标记不能证明来源真实、事先登记或统计独立。

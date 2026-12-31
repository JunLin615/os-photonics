# Finite part screening / 逐件验收

```sh
python -I -m os_photonics --python-example coating_lot | python -I -m os_photonics.coating_lot
```

```python
from os_photonics.coating_lot import solve
from os_photonics.utilities import guide

job = guide("coating_lot")["example"]
report = solve(**job)
print(report["pass_count"], report["status"])
for row in report["units"]:
    print(row["id"], row["status"], row["reason"])
```

Supply a named source, a fixed roster of distinct unit ids and a required
integer min_pass. Use one [coating_record](coating_batch.md) protocol
including design, receiver and any shared calibration CSVs. Its files
may contain common fit witnesses only. In records keyed by unit id give
additional embedded files, including at least one use_product holdout
for that unit. Omit the unit record entirely when unavailable. Optional
site_maps follow coating_record. Keep detector exposure holdouts in the
unit's holdouts by band id. List mandatory band ids in required_holdouts.
A missing required exposure prevents a pass. A known failure still fails.

Use one observation kind, measured or synthetic, across witnesses, parts
and receiver holdouts. Detector calibration retains its own provenance.
Keep private data local. Establish independent acquisitions and common
acceptance criteria before comparing units. Identical raw unit file hashes
across records mark all affected units unresolved. Inspect duplicates
and the original reports. Byte equality cannot prove shared acquisition,
and differing bytes cannot establish independence.

Each part counts once. Require every retained explanation to pass all
joint checks for a pass, and every explanation to fail for a fail.
Mixed grades, missing records and no eligible models remain unresolved.
pass_count spans definite passes through all units without a definite
failure. Compare both endpoints with min_pass. The synthetic 150 nm lot
uses 60% signal floors. A agrees with 36% reflection, B reads zero, C
is absent. Between one and two units pass, so requiring two is unresolved.
This describes only the listed units under the supplied models and
thresholds. No extrapolation to future production or confidence limits.

预先列出不重复件号和最低合格件数。protocol 沿用 coating_record 的设计、
接收与共用标定，公共 files 仅可放拟合见证片。records 按件号给各自的
内嵌光谱，至少一份成品独立留出。完全缺资料则省略该件记录。可逐件给
site_maps 和按波段编号的 holdouts。在 required_holdouts 列必需接收曝光。
缺必需曝光不能通过，已知失败仍判失败。

见证、成品与接收观测须同为合成或实测，标定来源另列。自行核实独立采集与
统一判据。跨件原文件摘要相同则相关件未决，检查 duplicates 和原报告。
字节相同未必同次采集，字节不同也不能证明独立。

逐件只计一次。所有保留解释均过联合判据才通过，均失败才失败。混合、缺件
或无模型未决。合成例仅考虑 150 nm，信号下限 60%。A 符合 36% 反射，B
读零，C 缺失。合格数为 1 至 2，要求至少 2 件时未决。结论仅限该名单和
所给模型，不推断未来量产良率或置信区间。

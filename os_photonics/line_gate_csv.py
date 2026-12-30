"""Load time-tagged quadratures and shared beam counts without inferring calibration."""
from copy import deepcopy
import csv
from decimal import Decimal, InvalidOperation
from hashlib import sha256
from io import StringIO
from pathlib import Path

FIELDS = ("source", "kind", "gate_id", "wavelength_nm", "channel", "c1", "c2", "c3", "c4")


def _wavelength(value):
    try:
        number = Decimal(str(value))
    except InvalidOperation as exc:
        raise ValueError("invalid vacuum wavelength in nm") from exc
    if not number.is_finite() or number <= 0:
        raise ValueError("require a positive finite vacuum wavelength in nm")
    return number


def read_gates(path, *, template, gate_ids, instrument):
    """Return a line_segments request plus raw identity and row assignments."""
    request = deepcopy(template)
    frame = request["frame"]
    phases, power = frame["phases"], frame["power"]
    if (not phases or not isinstance(gate_ids, (tuple, list)) or len(gate_ids) != len(phases)
            or frame["kind"] not in ("synthetic", "measured")
            or not all(isinstance(x, str) and x.strip() for x in (instrument, frame["source"], *gate_ids))
            or len(set(gate_ids)) != len(gate_ids)):
        raise ValueError("require provenance and unique gate identifiers")
    if "reference" in power or "calibration" in power:
        raise ValueError("separate power reference acquisitions are unsupported by this format")
    grid = [_wavelength(x["wavelength_nm"]) for x in request["setup"]["lines"]]
    if not grid or len(set(grid)) != len(grid):
        raise ValueError("require distinct monitored wavelengths")
    slots = {}

    def register(gate, channel, obj, field, width):
        if field in obj:
            raise ValueError("remove raw count arrays from the calibration template")
        slots[gate, channel] = (obj, field, width)

    register("", "power", power, "counts", 2)
    if power.get("zero_dark") is not True:
        register("", "power_dark", power, "dark_counts", 2)
    elif "dark_counts" in power:
        raise ValueError("unexpected shutter counts in zero-dark template")
    for gate, phase in zip(gate_ids, phases):
        register(gate, "signal", phase, "counts", 4)
        register(gate, "pilot", phase, "pilot_counts", 4)
        if "backgrounds" in phase:
            for key in ("signal", "pilot"):
                register(gate, key+"_dark", phase["backgrounds"][key], "dark_counts", 4)

    raw = Path(path).read_bytes()
    reader = csv.DictReader(StringIO(raw.decode("utf-8-sig"), newline=""), strict=True)
    if len(reader.fieldnames or []) != len(FIELDS) or set(reader.fieldnames) != set(FIELDS):
        raise ValueError("expected unique columns "+", ".join(FIELDS))
    records, trace = {}, []
    for row in reader:
        if (None in row or None in row.values() or row["source"] != frame["source"]
                or row["kind"] != frame["kind"]):
            raise ValueError(f"wrong source or malformed record at line {reader.line_num}")
        gate, channel = row["gate_id"], row["channel"]
        w = _wavelength(row["wavelength_nm"])
        key = gate, channel, w
        if (gate, channel) not in slots or w not in grid or key in records:
            raise ValueError(f"unexpected or duplicate record at line {reader.line_num}")
        width = slots[gate, channel][2]
        values = [row[k] for k in FIELDS[-4:]]
        if any(values[width:]) or any(not x.isascii() or not x.isdecimal() or len(x) > 16
                                      or int(x) > 10**15 for x in values[:width]):
            raise ValueError(f"invalid raw count at line {reader.line_num}")
        records[key] = list(map(int, values[:width]))
        trace.append(dict(line=reader.line_num, gate_id=gate, channel=channel, line_index=grid.index(w)))
    for (gate, channel), (obj, field, _) in slots.items():
        if any((gate, channel, w) not in records for w in grid):
            raise ValueError(f"missing observations for {gate!r} {channel}")
        obj[field] = [records[gate, channel, w] for w in grid]
    return dict(request=request, instrument=instrument, gate_ids=list(gate_ids),
                sha256=sha256(raw).hexdigest(), assignments=trace)

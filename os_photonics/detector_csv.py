"""Calibrate a linear receiver from one known-power exposure per condition."""
import csv
import hashlib
import io
import math
from pathlib import Path


def calibrate(path, *, source, instrument, kind, dark_A, saturation_A):
    """Read UTF-8 calibration points and retain unusable readings separately."""
    if kind not in ("synthetic", "measured") or not all(
            isinstance(s, str) and s.strip() for s in (source, instrument)):
        raise ValueError("provide source, instrument and measured or synthetic kind")
    if not all(type(x) in (int, float) and math.isfinite(x) for x in (dark_A, saturation_A)
               ) or dark_A < 0 or saturation_A <= 0:
        raise ValueError("provide nonnegative dark and positive saturation in A")
    raw = path if isinstance(path, bytes) else Path(path).read_bytes()
    data = csv.DictReader(io.StringIO(raw.decode("utf-8-sig"), newline=""), strict=True)
    fields = {"wavelength_nm", "angle_deg", "polarization", "reference_W", "raw_A"}
    bounded = "abs_error_A" in (data.fieldnames or [])
    if bounded:
        fields.update(("abs_error_A", "abs_error_W"))
    if set(data.fieldnames or []) != fields or len(data.fieldnames) != len(fields):
        raise ValueError("invalid detector CSV headers")
    rows, rejected, seen = [], [], set()
    for record in data:
        line = data.line_num
        if None in record or None in record.values():
            raise ValueError(f"ragged detector row at line {line}")
        w, a, power, current = (float(record[k]) for k in
                                ("wavelength_nm", "angle_deg", "reference_W", "raw_A"))
        pol = record["polarization"].strip()
        if (not all(map(math.isfinite, (w, a, power, current))) or w <= 0 or
                abs(a) >= 90 or pol not in ("s", "p") or power <= 0):
            raise ValueError(f"invalid detector conditions at line {line}")
        key = (w, a, pol)
        if key in seen:
            raise ValueError(f"duplicate detector conditions at line {line}")
        seen.add(key)
        row = dict(line=line, wavelength_nm=w, angle_deg=a, polarization=pol,
                   reference_W=power, raw_A=current)
        dp = di = 0.
        if bounded:
            dp, di = float(record["abs_error_W"]), float(record["abs_error_A"])
            if (not 0 <= dp < power or not 0 <= di or
                    not all(map(math.isfinite, (power+dp, current+di, current-di)))):
                raise ValueError(f"invalid absolute calibration errors at line {line}")
            row.update(abs_error_W=dp, abs_error_A=di)
        if dark_A >= saturation_A or current >= saturation_A:
            rejected.append(dict(row, reason="saturated"))
        elif current+di >= saturation_A:
            rejected.append(dict(row, reason="possible_saturation"))
        elif current+di < dark_A:
            rejected.append(dict(row, reason="below_dark"))
        else:
            limits = [max(0., current-di-dark_A)/(power+dp), (current+di-dark_A)/(power-dp)]
            q = limits if bounded else limits[0]
            if not all(map(math.isfinite, limits)):
                raise ValueError(f"detector response overflow at line {line}")
            rows.append(dict(row, responsivity_A_per_W=q))
    if not seen:
        raise ValueError("empty detector table")
    return dict(source=source, dark_A=dark_A, saturation_A=saturation_A,
                response_table=dict(kind=kind, instrument=instrument, rows=rows, rejected=rejected,
                                    raw_sha256=hashlib.sha256(raw).hexdigest()))


def attach(receiver, detector_files):
    """Bind calibration to named bands without replacing existing detector settings."""
    if not isinstance(detector_files, dict) or not detector_files.keys() <= {
            b["id"] for b in receiver["bands"]}:
        raise ValueError("detector_files must map known band ids to calibrations")
    bands = []
    for band in receiver["bands"]:
        if band["id"] in detector_files:
            meter = calibrate(**detector_files[band["id"]])
            settings = band.get("detector", {})
            if meter.keys() & settings.keys():
                raise ValueError("conflicting detector calibration")
            band = dict(band, detector={**settings, **meter})
        bands.append(band)
    return dict(receiver, bands=bands)

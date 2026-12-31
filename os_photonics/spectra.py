"""Import a single instrument/specimen power table from UTF-8 CSV."""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path


def _validate(source, specimen, instrument, kind, wavelength_unit, power_unit):
    if kind not in ("measured", "synthetic"):
        raise ValueError("kind must be measured or synthetic")
    if any(not isinstance(s, str) or not s.strip() for s in (source, specimen, instrument)):
        raise ValueError("source, specimen and instrument required")
    if wavelength_unit not in ("nm", "um") or power_unit not in ("fraction", "percent"):
        raise ValueError("unsupported units")


def read_spectrum(path, *, source, specimen, instrument, kind, wavelength_unit,
                  power_unit, passive_bounds=False):
    """Return a beam spectrum with explicit units and raw-file provenance."""
    _validate(source, specimen, instrument, kind, wavelength_unit, power_unit)
    raw = path if isinstance(path, bytes) else Path(path).read_bytes()
    data = csv.DictReader(io.StringIO(raw.decode("utf-8-sig"), newline=""), strict=True)
    required = {"wavelength", "angle_deg", "polarization"}
    if type(passive_bounds) is not bool:
        raise ValueError("passive_bounds must be boolean")
    errors = ("abs_error_R","abs_error_T") if passive_bounds else ("sigma_R","sigma_T")
    columns = data.fieldnames or []
    if (not required.issubset(columns) or len(columns) != len(set(columns))
            or set(columns) - required - {"R", "T", *errors}):
        raise ValueError("invalid or duplicate headers")

    def number(value):
        x = float(value)
        if not math.isfinite(x):
            raise ValueError(f"nonfinite number at line {data.line_num}")
        return x

    rows, seen = [], set()
    for record in data:
        if None in record or None in record.values():
            raise ValueError(f"ragged row at line {data.line_num}")
        w = number(record["wavelength"]) * (1000 if wavelength_unit == "um" else 1)
        angle = number(record["angle_deg"])
        pol = record["polarization"].strip()
        if not math.isfinite(w) or w <= 0 or abs(angle) >= 90 or pol not in ("s", "p", "unpolarized"):
            raise ValueError(f"invalid conditions at line {data.line_num}")
        key = (w, angle, pol)
        if key in seen and not passive_bounds:
            raise ValueError(f"duplicate conditions at line {data.line_num}")
        seen.add(key)
        row = dict(wavelength_nm=w, angle_deg=angle, polarization=pol, line=data.line_num)
        for field in ("R", "T", *errors):
            if record.get(field, "").strip():
                value = number(record[field]) / (100 if power_unit == "percent" else 1)
                if value < 0 or (field in errors and field[-1] not in row):
                    raise ValueError(f"invalid {field} at line {data.line_num}")
                row[field] = value
        if passive_bounds and any((k in row)!=(e in row) for k,e in zip(("R","T"),errors)):
            raise ValueError(f"explicit absolute error required at line {data.line_num}")
        lower = [max(0.,row.get(k,0)-(row.get(e,0) if passive_bounds else 0))
                 for k,e in zip(("R","T"),errors)]
        if not {"R", "T"}.intersection(row) or sum(lower)>1+1e-12:
            raise ValueError(f"missing or inconsistent power at line {data.line_num}")
        rows.append(row)
    if not rows:
        raise ValueError("empty spectrum")
    return dict(source=source, kind=kind, specimen=specimen, instrument=instrument,
                raw_sha256=hashlib.sha256(raw).hexdigest(), rows=rows,
                input_wavelength_unit=wavelength_unit, input_power_unit=power_unit,
                **({"passive_bounds": True} if passive_bounds else {}))


def read_windows(path, *, source, specimen, instrument, kind, wavelength_unit,
                 power_unit, target_nm):
    """Build one bandwindows request from uniform passbands with hard errors."""
    _validate(source, specimen, instrument, kind, wavelength_unit, power_unit)
    if (len(target_nm) != 2 or not all(math.isfinite(v) for v in target_nm)
            or not 0 < target_nm[0] < target_nm[1]):
        raise ValueError("target endpoints must increase in nm")
    raw = Path(path).read_bytes()
    data = csv.DictReader(io.StringIO(raw.decode("utf-8-sig"), newline=""), strict=True)
    fields = {"id", "lower", "upper", "angle_deg", "polarization", "T", "abs_error_T"}
    if set(data.fieldnames or []) != fields or len(data.fieldnames) != len(fields):
        raise ValueError("need unique window columns including abs_error_T")
    scale = 1000 if wavelength_unit == "um" else 1
    divisor = 100 if power_unit == "percent" else 1
    channel, rows, lines = None, [], {}
    for record in data:
        if None in record or None in record.values():
            raise ValueError(f"ragged row at line {data.line_num}")
        label = record["id"].strip()
        a, b = [float(record[k])*scale for k in ("lower", "upper")]
        angle, pol = float(record["angle_deg"]), record["polarization"].strip()
        value, error = [float(record[k])/divisor for k in ("T", "abs_error_T")]
        if (not label or label in lines or not all(map(math.isfinite, (a, b, angle, value, error)))
                or not 0 < a < b or abs(angle) >= 90 or pol not in ("s", "p", "unpolarized")
                or error < 0 or value+error < 0 or value-error > 1):
            raise ValueError(f"invalid window at line {data.line_num}")
        if channel is not None and (angle, pol) != channel:
            raise ValueError(f"mixed channels at line {data.line_num}")
        channel = angle, pol
        lines[label] = data.line_num
        rows.append(dict(id=label, range_nm=[a, b], T=value, abs_error_T=error))
    if not 1 <= len(rows) <= 512:
        raise ValueError("expected 1 to 512 windows")
    return dict(task="bandwindows", source=source, kind=kind, specimen=specimen,
                instrument=instrument, angle_deg=channel[0], polarization=channel[1],
                target_nm=list(target_nm), readings=rows, input_lines=lines,
                raw_sha256=hashlib.sha256(raw).hexdigest(),
                input_wavelength_unit=wavelength_unit, input_power_unit=power_unit)


def observations(table, *, split, quantity):
    """Convert one fully assigned table to point-kernel calibration rows."""
    if split not in ("fit", "holdout") or quantity not in ("R", "T"):
        raise ValueError("provide the data split and one power quantity")
    result = []
    for row in table["rows"]:
        sigma = row.get("sigma_" + quantity)
        if quantity not in row or sigma is None or sigma <= 0:
            raise ValueError(f"missing {quantity} or positive uncertainty at line {row['line']}")
        pol = row["polarization"]
        polarizations = ("s", "p") if pol == "unpolarized" else (pol,)
        samples = [dict(wavelength_nm=row["wavelength_nm"], angle_deg=row["angle_deg"],
                        polarization=p, weight=1/len(polarizations)) for p in polarizations]
        result.append(dict(id=f"{table['raw_sha256']}/{row['line']}/{quantity}",
                           split=split, kind=table["kind"], source=table["source"],
                           specimen=table["specimen"], instrument=table["instrument"],
                           quantity=quantity, value=row[quantity], sigma=sigma, samples=samples))
    return result


def rectangular_band(rows, *, source, coordinate, width, bins,
                     angle_width_deg=0, angle_bins=1):
    """Expand point observations into uniform incoherent midpoint quadrature."""
    if not isinstance(source, str) or not source.strip() or coordinate not in ("nm", "cm^-1"):
        raise ValueError("specify band provenance and nm or cm^-1")
    for span, n in ((width, bins), (angle_width_deg, angle_bins)):
        if not (0 <= span < math.inf and type(n) is int and n >= 1
                and ((span == 0) == (n == 1))):
            raise ValueError("use one bin for zero width and at least two otherwise")
    result = []
    for row in rows:
        if "instrument_band" in row or not row["samples"]:
            raise ValueError("expected unbroadened observations")
        expanded = []
        for s in row["samples"]:
            w, angle = s["wavelength_nm"], s["angle_deg"]
            center = w if coordinate == "nm" else 1e7/w
            if not (width/2 < center < math.inf and abs(angle)+angle_width_deg/2 < 90):
                raise ValueError("band extends outside the physical coordinate range")
            for i in range(bins):
                x = center+width*((i+0.5)/bins-0.5)
                wave = x if coordinate == "nm" else 1e7/x
                for j in range(angle_bins):
                    a = angle+angle_width_deg*((j+0.5)/angle_bins-0.5)
                    expanded.append(dict(s, wavelength_nm=wave, angle_deg=a,
                                         weight=s["weight"]/(bins*angle_bins)))
        band = dict(source=source, coordinate=coordinate, width=width, bins=bins,
                    angle_width_deg=angle_width_deg, angle_bins=angle_bins,
                    nominal_samples=row["samples"])
        result.append(dict(row, samples=expanded, instrument_band=band))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path")
    for name in ("source", "specimen", "instrument"):
        parser.add_argument("--" + name, required=True)
    parser.add_argument("--kind", required=True, choices=["synthetic", "measured"])
    parser.add_argument("--wavelength-unit", required=True, choices=["nm", "um"])
    parser.add_argument("--power-unit", required=True, choices=["fraction", "percent"])
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--passive-bounds",action="store_true",default=argparse.SUPPRESS,
                      help="read point coefficients with explicit absolute error bounds")
    mode.add_argument("--target-nm", nargs=2, type=float, default=argparse.SUPPRESS,
                        help="read rectangular windows and emit a calculation request")
    args = vars(parser.parse_args())
    reader = read_windows if "target_nm" in args else read_spectrum
    try:
        print(json.dumps(reader(**args), allow_nan=False))
    except (OSError, ValueError, csv.Error) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()


def sampled_band(rows, *, source, offsets, coordinate="nm"):
    """Convolve independent power observations with discrete joint slit weights."""
    if not isinstance(source, str) or not source.strip() or coordinate not in ("nm", "cm^-1"):
        raise ValueError("specify profile provenance and nm or cm^-1")
    if not isinstance(offsets, list) or not offsets:
        raise ValueError("supply spectral offset, angular offset and relative power triples")
    for triple in offsets:
        if (not isinstance(triple, (list, tuple)) or len(triple) != 3 or
                not all(type(v) in (float, int) and math.isfinite(v) for v in triple)
                or triple[2] < 0):
            raise ValueError("expected finite offsets and nonnegative power")
    total = math.fsum(t[2] for t in offsets)
    if not total:
        raise ValueError("empty response")
    result = []
    for row in rows:
        if "instrument_band" in row or not row["samples"]:
            raise ValueError("expected unbroadened observations")
        expanded = []
        for s in row["samples"]:
            center = s["wavelength_nm"] if coordinate == "nm" else 1e7/s["wavelength_nm"]
            for delta, tilt, power in offsets:
                if not power:
                    continue
                x, a = center + delta, s["angle_deg"] + tilt
                if not (0 < x < math.inf and abs(a) < 90):
                    raise ValueError("profile extends outside physical range")
                expanded.append(dict(s, angle_deg=a, wavelength_nm=x if coordinate == "nm" else 1e7/x,
                                     weight=s["weight"]*(power/total)))
        band = dict(source=source, coordinate=coordinate, offsets=offsets, nominal_samples=row["samples"])
        result.append(dict(row, samples=expanded, instrument_band=band))
    return result

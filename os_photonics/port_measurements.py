"""Convert offline, coherent, per-unit-length port observations to portfit."""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path


def import_portfit(spec, csv_path):
    """Build a portfit request from one channel-resolved CSV and acquisition spec."""
    keys = {"channels", "source", "instrument", "calibration", "kind",
            "length_unit", "wave_unit", "phase"}
    if not isinstance(spec, dict) or set(spec) != keys:
        raise ValueError(f"expected metadata fields {sorted(keys)}")

    def label(value):
        return isinstance(value, str) and value and value.strip() == value

    channels = spec["channels"]
    if (not isinstance(channels, list) or not 1 <= len(channels) <= 32
            or not all(map(label, channels)) or len(set(channels)) != len(channels)):
        raise ValueError("expected 1 to 32 distinct ordered channels")
    if not all(label(spec[k]) for k in ("source", "instrument", "calibration")):
        raise ValueError("source, instrument and calibration required")
    if spec["kind"] not in ("synthetic", "measured"):
        raise ValueError("unknown observation kind")
    if spec["phase"] not in ("exp(-iwt)", "exp(+iwt)"):
        raise ValueError("explicit exp(-iwt) or exp(+iwt) required")
    if (spec["length_unit"] not in ("nm", "um")
            or spec["wave_unit"] not in ("sqrt(W/m)", "sqrt(mW/m)")):
        raise ValueError("expected nm or um and sqrt(W/m) or sqrt(mW/m)")
    length = 1000 if spec["length_unit"] == "um" else 1
    wave = math.sqrt(0.001) if spec["wave_unit"] == "sqrt(mW/m)" else 1
    sign = -1 if spec["phase"] == "exp(+iwt)" else 1
    raw = Path(csv_path).read_bytes()
    rows = csv.DictReader(io.StringIO(raw.decode("utf-8-sig"), newline=""), strict=True)
    fields = ["id", "split", "channel", "wavelength", "reference_plane",
              "in_re", "in_im", "out_re", "out_im"]
    headers = sorted(rows.fieldnames or [])
    weighted = headers == sorted(fields + ["sigma"])
    if not weighted and headers != sorted(fields):
        raise ValueError("invalid or duplicate CSV headers")

    def number(key, factor):
        try:
            value = float(row[key]) * factor
        except ValueError as exc:
            raise ValueError(f"invalid {key} on line {rows.line_num}") from exc
        if not math.isfinite(value):
            raise ValueError(f"nonfinite {key} on line {rows.line_num}")
        return value

    planes, groups = {}, {}
    wavelength = None
    for row in rows:
        line = rows.line_num
        if None in row or None in row.values():
            raise ValueError(f"ragged row on line {line}")
        name, split, channel = row["id"], row["split"], row["channel"]
        if not label(name) or split not in ("fit", "holdout") or channel not in channels:
            raise ValueError(f"invalid id, split or channel on line {line}")
        w = number("wavelength", length)
        if w <= 0 or (wavelength is not None and w != wavelength):
            raise ValueError(f"expected one positive wavelength on line {line}")
        wavelength = w
        plane = number("reference_plane", length)
        if planes.setdefault(channel, plane) != plane:
            raise ValueError(f"inconsistent reference plane on line {line}")
        sigma = number("sigma", wave) if weighted else None
        if weighted and sigma <= 0:
            raise ValueError(f"expected positive sigma on line {line}")
        part, uncertainty, data = groups.setdefault(name, (split, sigma, {}))
        if part != split or uncertainty != sigma or channel in data:
            raise ValueError(f"duplicate channel or inconsistent trial on line {line}")
        data[channel] = ([number("in_re", wave), number("in_im", sign * wave)],
                         [number("out_re", wave), number("out_im", sign * wave)], line)

    trials, holdout = [], []
    drives = {"fit": set(), "holdout": set()}
    for name, (split, sigma, data) in groups.items():
        if len(data) != len(channels):
            raise ValueError(f"incomplete channel set for {name}")
        incident, outgoing, lines = [list(column) for column in
                                     zip(*(data[c] for c in channels))]
        for vector in (incident, outgoing):
            power = sum(x*x for pair in vector for x in pair)
            if not math.isfinite(power) or (vector is incident and power == 0):
                raise ValueError(f"invalid power for {name}")
        drives[split].add(tuple(map(tuple, incident)))
        trial = dict(id=name, incident=incident, outgoing=outgoing, csv_lines=lines)
        if weighted:
            trial["sigma"] = sigma
        (trials if split == "fit" else holdout).append(trial)
    if not trials or not holdout or drives["fit"] & drives["holdout"]:
        raise ValueError("need nonempty fit and holdout with disjoint excitations")
    provenance = dict(spec, channels=list(channels), csv_sha256=hashlib.sha256(raw).hexdigest(),
                      fit_count=len(trials), holdout_count=len(holdout),
                      distinct_fit_drives=len(drives["fit"]),
                      distinct_holdout_drives=len(drives["holdout"]))
    return dict(task="portfit", source=spec["source"], channels=list(channels),
                wavelength_nm=wavelength, reference_planes_nm=[planes[c] for c in channels],
                phase="exp(-iwt)", wave_unit="sqrt(W/m)", provenance=provenance,
                trials=trials, holdout=holdout)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("spec", type=Path)
    parser.add_argument("csv", type=Path)
    args = parser.parse_args()
    spec = json.loads(args.spec.read_text(encoding="utf-8-sig"))
    print(json.dumps(import_portfit(spec, args.csv), allow_nan=False))


if __name__ == "__main__":
    main()

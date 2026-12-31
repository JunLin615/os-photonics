"""Page incoherent stack rays or open-lattice spectral fields. Trusted local archives."""
import argparse
from hashlib import sha256
from itertools import islice
import json
from pathlib import Path
import sys

from . import session


def _encode(data):
    return json.dumps(data, allow_nan=False, separators=(",", ":")).encode("ascii")


def _solve(stack, source, rays, page_size, emit):
    if type(page_size) is not int or page_size < 1:
        raise ValueError("positive page_size required")
    rays = iter(rays)
    bands = {}
    total = 0.
    moment = [0.] * 3
    count = 0
    with session() as run:
        while True:
            batch = list(islice(rays, page_size))
            if not batch:
                break
            page = run(dict(task="beam", stack=stack, source=source, rays=batch))["result"]
            # Keep ray order across boundaries. Summing per-page centroids or
            # adding page totals would change rounding and lose zero-heat cases.
            for ray, sample, heat in zip(batch, page["samples"], page["heat"]["power_W"]):
                band = ray["band"]
                if band not in bands:
                    bands[band] = dict(incident_W=0., uncovered_W=0, unknown_R_W=0,
                                       unknown_T_W=0, max_missing_R_W=0, max_missing_T_W=0,
                                       reflected_W=0., transmitted_W=0., absorbed_W=0.)
                b = bands[band]
                power = float(ray["power_W"])
                b["incident_W"] += power
                b["reflected_W"] += power * float(sample["R"])
                b["transmitted_W"] += power * float(sample["T"])
                b["absorbed_W"] += heat
                total += heat
                for j, x in enumerate(ray["point_m"]):
                    moment[j] += float(x) * heat
            emit(count, batch, page)
            count += len(batch)
            del page, batch
    if not count:
        raise ValueError("empty beam")
    balance = 0.
    for b in bands.values():
        for key, name in [("transmitted_W", "transmission"), ("reflected_W", "reflection")]:
            b[name+"_bounds"] = [b[key]/b["incident_W"]]*2
        balance = balance + b["incident_W"] - b["reflected_W"] - b["transmitted_W"]
    summary = dict(bands=bands, centroid_m=[x/total for x in moment] if total else None,
                   balance_error_W=balance-total,
                   heat=dict(frame="bench", source=source, total_W=total))
    _encode(summary)
    return count, summary


def _calculate(header, items, page_size, emit):
    if "current" not in header:
        return _solve(**header, rays=items, page_size=page_size, emit=emit)
    from . import yee_current
    if type(page_size) is not int or page_size < 1:
        raise ValueError("positive page_size required")
    job = header["current"]
    if job.get("method") != "open" or "wavelengths_nm" in job or job.get("contour_samples") is not None:
        raise ValueError("provide method=open without wavelengths_nm or contour inversion")
    items = iter(items)
    count = 0
    statuses = {}
    previous = 0.
    while True:
        waves = list(islice(items, page_size))
        if not waves:
            break
        for w in waves:
            if type(w) not in (float, int) or not w > previous:
                raise ValueError("stream wavelengths in increasing order")
            previous = w
        page = yee_current.solve(**job, wavelengths_nm=waves)
        # Constant source histories and material definitions live once in the header.
        del page["request"]
        for line in page["lines"]:
            status = line["status"]
            statuses[status] = statuses.get(status, 0)+1
        emit(count, waves, page)
        count += len(waves)
        del page, line
    if not count:
        raise ValueError("empty wavelength sequence")
    return count, dict(statuses=statuses)


def write(directory, *, stack=None, source=None, rays=None, current=None,
          wavelengths_nm=None, page_size=128, max_bytes=None):
    """Consume an iterable once. Publish a manifest only after every page succeeds."""
    if current is None and wavelengths_nm is None and rays is not None:
        header, items = dict(stack=stack, source=source), rays
    elif current is not None and wavelengths_nm is not None and stack is source is rays is None:
        header, items = dict(current=current), wavelengths_nm
    else:
        raise ValueError("choose stack/source/rays or current/wavelengths_nm")
    if max_bytes is not None and (type(max_bytes) is not int or max_bytes < 0):
        raise ValueError("invalid max_bytes")
    header = json.loads(_encode(header))
    root = Path(directory)
    root.mkdir(mode=0o700)
    size = 0

    def put(name, raw):
        nonlocal size
        size += len(raw)
        if max_bytes is not None and size > max_bytes:
            raise ValueError("max_bytes exceeded")
        with (root/name).open("xb") as f:
            f.write(raw)

    def emit(start, batch, page):
        number = start // page_size
        for suffix, value in (("input", batch), ("result", page)):
            raw = _encode(value)
            put(f"{number}.{suffix}", raw)
            put(f"{number}.{suffix}.sha256", sha256(raw).hexdigest().encode("ascii"))

    count, summary = _calculate(header, items, page_size, emit)
    manifest = dict(format="result-pages/1", header=header, count=count,
                    page_size=page_size, summary=summary)
    raw = _encode(manifest)
    put("manifest.sha256", sha256(raw).hexdigest().encode("ascii"))
    put("pending", raw)
    (root/"pending").rename(root/"manifest.json")
    return dict(count=count, summary=summary, bytes=size)


def _manifest(directory):
    root = Path(directory)
    raw = (root/"manifest.json").read_bytes()
    if sha256(raw).hexdigest() != (root/"manifest.sha256").read_text("ascii"):
        raise ValueError("damaged manifest")
    m = json.loads(raw)
    if m["format"] != "result-pages/1":
        raise ValueError("unknown archive")
    return m


def _range(directory, m, first, count):
    root = Path(directory)
    if (type(first) is not int or type(count) is not int or first < 0 or
            count < 1 or first+count > m["count"]):
        raise ValueError("invalid record range")
    stride = m["page_size"]
    for i in range(first//stride, (first+count-1)//stride+1):
        def load(suffix):
            name = f"{i}.{suffix}"
            raw = (root/name).read_bytes()
            if sha256(raw).hexdigest() != (root/(name+".sha256")).read_text("ascii"):
                raise ValueError(f"damaged {name}")
            return json.loads(raw)
        batch = load("input")
        if len(batch) != min(stride, m["count"]-i*stride):
            raise ValueError("wrong page length")
        yield i, batch, load("result")


def read(directory, first=0, count=1):
    """Yield rays with film results and heat, or individual spectral lines."""
    m = _manifest(directory)
    for i, batch, page in _range(directory, m, first, count):
        start = i*m["page_size"]
        for j in range(max(0, first-start), min(len(batch), first+count-start)):
            if "current" in m["header"]:
                yield dict(index=start+j, line=page["lines"][j])
            else:
                yield dict(index=start+j, ray=batch[j], sample=page["samples"][j],
                           heat_W=page["heat"]["power_W"][j])


def replay(directory, first=0, count=1):
    """Recompute touched pages exactly. A full run also checks the global reduction."""
    m = _manifest(directory)
    changed = []
    pages = 0
    expected = None

    def inputs():
        nonlocal pages, expected
        for i, batch, page in _range(directory, m, first, count):
            pages += 1
            expected = i, page
            yield from batch

    def compare(start, batch, page):
        i, saved = expected
        if saved != page:
            changed.append(i)

    _, summary = _calculate(m["header"], inputs(), m["page_size"], compare)
    full = first == 0 and count == m["count"]
    return dict(pages=pages, changed=changed, summary_matches=summary == m["summary"] if full else None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["write", "read", "replay"])
    parser.add_argument("directory")
    parser.add_argument("--first", type=int, default=0)
    parser.add_argument("--count", type=int, default=1)
    args = parser.parse_args()
    if args.action == "write":
        header = json.loads(next(sys.stdin))
        key = "wavelengths_nm" if "current" in header else "rays"
        header[key] = map(json.loads, sys.stdin)
        print(json.dumps(write(args.directory, **header)))
    elif args.action == "read":
        for item in read(args.directory, args.first, args.count):
            print(json.dumps(item))
    else:
        print(json.dumps(replay(args.directory, args.first, args.count)))

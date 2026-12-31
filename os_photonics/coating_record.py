"""Self-contained coating qualification from embedded UTF-8 CSV spectra."""
import json
import sys

from .coating_files import run


def solve(*, design, receiver, files, site_maps=None):
    """Keep source text with the request. Never dereference filenames on replay."""
    spectra = []
    for item in files:
        spec = dict(item)
        text = spec.pop("text", None)
        if "path" in spec or not isinstance(text, str):
            raise ValueError("expected embedded spectrum text without a path")
        spectra.append(dict(spec, path=text.encode("utf-8")))
    return run(design=design, receiver=receiver, files=spectra, site_maps=site_maps)


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))

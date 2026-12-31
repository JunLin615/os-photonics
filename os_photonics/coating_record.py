"""Self-contained coating qualification from embedded UTF-8 CSV spectra."""
import json
import sys

from .coating_files import run


def solve(*, design, receiver, files, site_maps=None, detector_files=None):
    """Keep source text with the request. Never dereference filenames on replay."""
    def embedded(item):
        spec = dict(item)
        text = spec.pop("text", None)
        if "path" in spec or not isinstance(text, str):
            raise ValueError("expected embedded spectrum text without a path")
        return dict(spec, path=text.encode("utf-8"))

    spectra = [embedded(item) for item in files]
    if detector_files is not None:
        detector_files = {key: embedded(value) for key, value in detector_files.items()}
    return run(design=design, receiver=receiver, files=spectra, site_maps=site_maps,
               detector_files=detector_files)


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))

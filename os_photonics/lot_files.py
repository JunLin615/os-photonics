"""Bundle a local CSV folder into a portable coating_manifest study."""
import argparse
import json
import sys
from pathlib import Path

from . import archive
from .coating_manifest import supplement


def _unique(items):
    result = {}
    for key, value in items:
        if key in result:
            raise ValueError(f"duplicate JSON key {key!r}")
        result[key] = value
    return result


def prepare(descriptor, *, saved=None):
    """Resolve explicit CSV text slots once. Archived requests never read files."""
    path = Path(descriptor).resolve(strict=True)
    folder = path.parent
    cache = {}

    def embed(value):
        if isinstance(value, list):
            return [embed(item) for item in value]
        if not isinstance(value, dict):
            return value
        if set(value) == {"csv_file"}:
            label = value["csv_file"]
            if not isinstance(label, str) or Path(label).is_absolute():
                raise ValueError("use a relative CSV filename")
            file = (folder / label).resolve(strict=True)
            if (folder not in file.parents or file.suffix.lower() != ".csv"
                    or not file.is_file()):
                raise ValueError("expected a CSV file within the descriptor folder")
            if file not in cache:
                cache[file] = file.read_bytes().decode("utf-8")
            return cache[file]
        return {key: embed(item) for key, item in value.items()}

    data = embed(json.loads(path.read_text(encoding="utf-8-sig"), object_pairs_hook=_unique))
    if not isinstance(data, dict):
        raise ValueError("expected a JSON object")
    if saved is not None:
        return supplement(saved, **data)
    return dict(utility="coating_manifest", arguments=data)


def write(descriptor, destination, *, source, name="lot", previous=None, project=None):
    """Solve one new or supplemented study and return its archive entry."""
    saved = archive.read(previous, name) if previous is not None else None
    request = prepare(descriptor, saved=saved)
    row = dict(id=name, request=request, paths=[["status"], ["pass_count"]])
    return archive.write(destination, [row], source=source, project=project)["entries"][0]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("descriptor")
    parser.add_argument("destination")
    parser.add_argument("--source", required=True)
    parser.add_argument("--name", default="lot")
    parser.add_argument("--previous")
    try:
        entry = write(**vars(parser.parse_args()))
    except (OSError, ValueError, KeyError, TypeError) as error:
        parser.error(str(error))
    print(json.dumps(entry, allow_nan=False))
    sys.exit(0 if entry["ok"] else 1)

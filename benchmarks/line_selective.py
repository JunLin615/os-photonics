"""Use an observed total gap only below the unconditional dose threshold. #1110 comment 8235988418."""
import json
from pathlib import Path
import sys
from flint import ctx

sys.path.insert(0, str(Path(__file__).resolve().parent))
from line_dose_sort import study


if __name__ == "__main__":
    with ctx.workprec(224), Path(sys.argv[1]).open() as source:
        for extra in (False, True):
            source.seek(0)
            for row in study(source, selective=True, extra=extra):
                if row["mode"] == "sort":
                    print(json.dumps(row, allow_nan=False))

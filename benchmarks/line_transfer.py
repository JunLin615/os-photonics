"""Joint count and brightness bounds. #1110 comment 8232507559."""
import json
from pathlib import Path
import sys
from flint import ctx

sys.path.insert(0, str(Path(__file__).resolve().parent))
from line_brightness import study


if __name__ == "__main__":
    with ctx.workprec(224):
        for error in ("1e-5", ".01", ".1"):
            for row in study(error):
                print(json.dumps(dict(error=error, **row), allow_nan=False))

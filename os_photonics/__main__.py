import json
import sys

from . import solve


def main():
    try:
        print(json.dumps(solve(json.load(sys.stdin)), allow_nan=False))
    except (ValueError, OSError) as exc:
        sys.exit(str(exc))


if __name__ == "__main__":
    main()

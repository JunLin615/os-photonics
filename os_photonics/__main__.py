import argparse
import json
import subprocess
import sys
from pathlib import Path

from . import solve


def main():
    parser = argparse.ArgumentParser(description="Read optical requests on stdin.")
    parser.add_argument("--jsonl", action="store_true",
                        help="report one outcome per line and continue after invalid requests")
    args = parser.parse_args()
    try:
        if args.jsonl:
            command = ["node", str(Path(__file__).with_name("cli.cjs")), "--jsonl"]
            sys.exit(subprocess.call(command))
        print(json.dumps(solve(json.load(sys.stdin)), allow_nan=False))
    except (ValueError, OSError) as exc:
        sys.exit(str(exc))


if __name__ == "__main__":
    main()

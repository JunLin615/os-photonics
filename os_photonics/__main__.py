import argparse
import json
import subprocess
import sys
from pathlib import Path

from . import solve


def main():
    parser = argparse.ArgumentParser(description="Read optical requests on stdin.")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--manual", nargs="?", const="", metavar="FILE",
                      help="list bundled Markdown or print one page as plain text")
    mode.add_argument("--find", metavar="TEXT", help="search all installed Markdown by line")
    mode.add_argument("--coverage", nargs="?", const="", metavar="TEXT",
                      help="search installed PLAN coverage by substring")
    mode.add_argument("--python-guide",nargs="?",const="",metavar="NAME",
                      help="list selected Python utilities or read one bundled guide")
    mode.add_argument("--python-example",metavar="NAME",
                      help="print one complete utility stdin request")
    mode.add_argument("--jsonl", action="store_true",
                        help="report one outcome per line and continue after invalid requests")
    args = parser.parse_args()
    try:
        if args.manual is not None or args.find is not None:
            from .coverage import manual
            if args.manual:
                sys.stdout.write(manual(args.manual))
            else:
                print(json.dumps(manual(query=args.find or ""),ensure_ascii=False))
            return
        if args.coverage is not None:
            from .coverage import search
            print(json.dumps(search(args.coverage), ensure_ascii=False))
            return
        if args.python_guide is not None or args.python_example is not None:
            from .utilities import guide
            data = guide(args.python_example if args.python_example is not None else args.python_guide or None)
            print(json.dumps(data if args.python_example is None else data["example"],allow_nan=False))
            return
        if args.jsonl:
            command = ["node", str(Path(__file__).with_name("cli.cjs")), "--jsonl"]
            sys.exit(subprocess.call(command))
        print(json.dumps(solve(json.load(sys.stdin)), allow_nan=False))
    except (ValueError, OSError) as exc:
        sys.exit(str(exc))


if __name__ == "__main__":
    main()

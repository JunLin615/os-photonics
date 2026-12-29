"""Offline Python interface to the bundled Node kernels."""
import json
import subprocess
from pathlib import Path


def solve(request):
    """Solve one JSON-compatible request or an ordered list of requests."""
    process = subprocess.run(
        ["node", str(Path(__file__).with_name("cli.cjs"))],
        input=json.dumps(request, allow_nan=False),
        capture_output=True, text=True, encoding="utf-8",
    )
    if process.returncode:
        raise ValueError(process.stderr.strip())
    return json.loads(process.stdout)


def solve_iter(requests):
    """Yield one outcome per request using a single worker with bounded input."""
    with subprocess.Popen(
        ["node", str(Path(__file__).with_name("cli.cjs")), "--jsonl"],
        stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, encoding="utf-8",
    ) as worker:
        try:
            errors = False
            for line, request in enumerate(requests, 1):
                worker.stdin.write(json.dumps(request, allow_nan=False) + "\n")
                worker.stdin.flush()
                record = worker.stdout.readline()
                if not record:
                    raise RuntimeError(f"worker stopped at request {line}")
                outcome = json.loads(record)
                if outcome["line"] != line:
                    raise RuntimeError("worker returned a mismatched response")
                errors |= not outcome["ok"]
                yield outcome
            worker.stdin.close()
            if worker.wait() != int(errors):
                raise RuntimeError("unexpected worker exit")
        finally:
            if worker.poll() is None:
                worker.terminate()

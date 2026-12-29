"""Offline Python interface to the bundled Node kernels."""
from contextlib import contextmanager
import json
import threading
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


@contextmanager
def _worker():
    with subprocess.Popen(
        ["node", str(Path(__file__).with_name("cli.cjs")), "--jsonl"],
        stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, encoding="utf-8",
    ) as worker:
        errors = False
        line = 0
        active = True
        busy = threading.Lock()

        def exchange(request):
            nonlocal line, errors
            if not active:
                raise RuntimeError("worker is closed")
            if not busy.acquire(blocking=False):
                raise RuntimeError("worker handles one request at a time")
            try:
                payload = json.dumps(request, allow_nan=False)
                line += 1
                worker.stdin.write(payload + "\n")
                worker.stdin.flush()
                record = worker.stdout.readline()
                if not record:
                    raise RuntimeError(f"worker stopped at request {line}")
                outcome = json.loads(record)
                if outcome["line"] != line:
                    raise RuntimeError("worker returned a mismatched response")
                errors |= not outcome["ok"]
                return outcome
            finally:
                busy.release()

        try:
            yield exchange
            worker.stdin.close()
            if worker.wait() != int(errors):
                raise RuntimeError("unexpected worker exit")
        finally:
            active = False
            if worker.poll() is None:
                worker.terminate()


@contextmanager
def session():
    """Yield a sequential solver for adaptive requests using one local Node process."""
    with _worker() as exchange:
        def run(request):
            outcome = exchange(request)
            if not outcome["ok"]:
                raise ValueError(outcome["error"])
            return outcome["data"]
        yield run


def solve_iter(requests):
    """Yield one outcome per request using a single worker with bounded input."""
    with _worker() as exchange:
        for request in requests:
            yield exchange(request)

"""Read trusted transient SQLite archives with only Python's standard library."""
import hashlib
import json
import sqlite3
from contextlib import closing
from pathlib import Path


def _digest(step, kind, index, data):
    return hashlib.sha256(f"{step}/{kind}/{index}/".encode()+data).digest()


def _row(db, step, kind, index):
    result = db.execute("SELECT data,digest FROM records WHERE step=? AND kind=? AND i=?",
                        (step, kind, index)).fetchone()
    if result is None or _digest(step, kind, index, result[0]) != result[1]:
        raise ValueError(f"missing or damaged {step}/{kind}/{index}")
    return json.loads(result[0])


def read(filename, *, step, cells=(), nodes=(), edge_blocks=(), include_job=False):
    """One-based interval end, zero-based cell and node IDs, in requested order."""
    if type(step) is not int or step < 1:
        raise ValueError("positive step required")
    uri = Path(filename).resolve().as_uri()+"?mode=ro"
    with closing(sqlite3.connect(uri, uri=True)) as db:
        out = dict(summary=_row(db, step, "summary", 0))
        for kind, indices in (("cells", cells), ("nodes", nodes)):
            out[kind] = []
            for i in indices:
                if type(i) is not int or i < 0:
                    raise ValueError("invalid index")
                out[kind].append(_row(db, step, kind, i))
        if edge_blocks:
            out["edge_blocks"] = []
            for line,block in edge_blocks:
                if any(type(i) is not int or i<0 for i in (line,block)):
                    raise ValueError("invalid line or block index")
                out["edge_blocks"].append(_row(db, step, f"edges/{line}", block))
        if include_job:
            out["job"] = _row(db, 0, "job", 0)
        return out


if __name__ == "__main__":
    import sys
    print(json.dumps(read(sys.argv[1], **json.load(sys.stdin)), allow_nan=False))

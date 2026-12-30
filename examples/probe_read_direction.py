"""Deterministic directional checks for drift decisions. #7 8234994666."""
import json
import numpy as np
from probe_read import study


def directions():
    for project in (False, True):
        for sign in (1, -1):
            def direction(root, b, h, change):
                v = np.linalg.solve(root, change)
                if project:
                    q = np.linalg.qr(np.linalg.solve(root, np.column_stack((b, h))))[0]
                    v -= q@(q.T@v)
                if not np.linalg.norm(v):
                    raise ArithmeticError("no direction to test")
                return sign*v

            for row in study(direction):
                yield dict(project=project, sign=sign, **row)


if __name__ == "__main__":
    for row in directions():
        print(json.dumps(row, allow_nan=False))

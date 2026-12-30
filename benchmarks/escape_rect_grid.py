"""Axis changes and held angular grids for the same rectangles. #7 8237937750."""
from itertools import combinations
import json
import numpy as np
from escape_rect import channel, LINES, CASES, metrics


def study():
    for depth in (500000, 500381.30, 499731):
        grids = [(768,192), (1152,192), (1664,192)]
        if depth == 500000:
            grids += [(768,96), (384,192), (384,96)]
        readings = {}
        for nx, ny in grids:
            data = np.array([channel(line, depth, nx, ny) for line in LINES]).T
            readings[nx, ny] = [metrics(r.tolist()) for r in data]
        for i, (width, angle) in enumerate(CASES):
            def distance(a, b):
                x, y = readings[a][i], readings[b][i]
                return max(abs(x["share"]-y["share"]), abs(x["signal"]-y["signal"]),
                           max(abs(u-v) for u,v in zip(x["T"],y["T"])))
            gap = max(distance(a,b) for a,b in combinations(grids[:3],2))
            finest = readings[grids[2]][i]
            status = "unresolved" if gap > 1e-5 else "within" if (
                finest["share"] <= .08 and finest["signal"] >= .70) else "outside"
            yield dict(depth_nm=depth, width_nm=width, angle_deg=angle, gap=gap, status=status,
                       readings={f"{a}x{b}": readings[a,b][i] for a,b in grids},
                       **(dict(x_gap=distance((384,96),(768,96)), y_gap=distance((384,96),(384,192)))
                          if depth == 500000 else {}))


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False), flush=True)

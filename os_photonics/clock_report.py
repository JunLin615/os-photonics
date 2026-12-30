"""Fit common clock and power on one protocol and forecast another."""


def solve(*, source, geometry, training, bands_K, forecast, radius, multiplier,
          resolution, max_nodes, padding_K=0., include_boxes=False):
    """Use one fixed spatial source and receiver list for both protocols."""
    try:
        import numpy as np
    except ModuleNotFoundError as exc:
        if exc.name != "numpy":
            raise
        return dict(status="missing_dependency", package=exc.name, prediction_K=None)
    from .cooling_clock import prepare, envelope
    from .clock_fit import fit, predict, inner

    if not isinstance(source, str) or not source.strip() or type(include_boxes) is not bool:
        raise ValueError("provide a source description and boolean include_boxes")
    table = prepare(**geometry)
    model = envelope(prepared=table, radius=radius, **training)
    target = envelope(prepared=table, radius=radius, **forecast)
    result = fit(model=model, bands_K=bands_K, multiplier=multiplier,
                 resolution=resolution, max_nodes=max_nodes, padding_K=padding_K)
    boxes = result["boxes"]
    record = dict(status=result["status"], source=source, visited=result["visited"],
                  retained=len(boxes), prediction_K=None, witness=None)
    if include_boxes:
        record["boxes"] = boxes
    if boxes:
        a, b, x, y = np.array(boxes).T
        record.update(offset=[float(a.min()), float(b.max())],
                      multiplier=[float(x.min()), float(y.max())],
                      prediction_K=predict(model=target, boxes=boxes, padding_K=padding_K).tolist())
        points = inner(model=model, boxes=boxes, bands_K=bands_K, padding_K=padding_K)
        if points:
            mid, low, high = points[0]
            record["witness"] = dict(offset=mid, multiplier=low/2+high/2)
    return record


if __name__ == "__main__":
    import json
    import sys

    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))

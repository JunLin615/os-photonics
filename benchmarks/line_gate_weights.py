"""Known gates but uncertain target weights. #1110 comment 8234648949."""
import json
import sys
from flint import arb, ctx
from os_photonics.line_segments import weight_box
from os_photonics.line_readback import render_force
from os_photonics.line_force import prepare


def study(stream):
    bases = {}
    for row in map(json.loads, stream):
        if row["mode"] != "tagged":
            continue
        gates = row["result"]["gates"]
        swapped = next(stream)
        control = json.loads(swapped)
        assert control["mode"] == "swapped" and control["frame"]["phases"] == row["frame"]["phases"][::-1]
        key = json.dumps(row["setup"], sort_keys=True)
        if key not in bases:
            bases[key] = prepare(**row["setup"])
        signal = [sum(arb(w)*(arb(str(d))+s*arb(str(row["half"]))).cos()
                      for w, s in zip((".1", ".9"), (-sign, sign)))
                  for d, sign in zip(row["delta"], (1, -1))]
        reverse = [sum(b*v for (a, b), v in zip(model, signal)) for model in bases[key]]
        floor = arb(row["frame"]["floor_N"])
        for lo, hi in ((899, 901), (890, 910), (800, 1000), (0, 1000)):
            bounds = [[str(lo)+"/1000", str(hi)+"/1000"],
                      [str(1000-hi)+"/1000", str(1000-lo)+"/1000"]]

            def hull(field):
                return [weight_box(list(map(arb, column)), bounds)
                        for column in zip(*(g[field] for g in gates))]

            values = hull("force_N")
            imag = hull("imaginary")
            formatted, signs = render_force(values, floor)
            yield dict(pair=row["pair"], delta=row["delta"], draw=row["draw"], n=row["n"],
                       half=row["half"], bounds=bounds, signs=signs, force_N=formatted, imaginary=imag,
                       covered=all(v.contains(arb(t)) for v, t in zip(values, row["truth_N"])),
                       phase_covered=all(v.contains(arb(t)) for v, t in zip(imag, row["imaginary"])),
                       includes_swapped=all(v.contains(t) for v, t in zip(values, reverse)))


if __name__ == "__main__":
    with ctx.workprec(224):
        for row in study(sys.stdin):
            print(json.dumps(row, default=lambda x: x.str(more=True), allow_nan=False))

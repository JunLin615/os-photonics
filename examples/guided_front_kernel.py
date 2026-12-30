"""Front kernel checks retaining the original duration budgets."""
import argparse
import json
from os_photonics.guided_thermal_report import example, assess


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--double", action="store_true")
    args = parser.parse_args()
    errors = [[p, t] for p in (.0001, .001, .005) for t in (None, 1e-8, 1e-7)]
    errors += [[p, t, w] for p in (.001, .005) for t in (1e-8, 1e-7) for w in (5e-5, 2e-4, 1e-3)]
    for f in (.2, .45, .5):
        data = dict(example("disturbance"), peak_W=.6*f, cells=2048, phases=1024, errors=errors,
                    paired=True, pulse_shifts=[.1, .5, 1., 2., 4., 8.])
        if args.double:
            data.update(double_shift=True)
        print(json.dumps(assess(**data), allow_nan=False), flush=True)

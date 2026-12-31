"""Synthetic device with frequency-dependent mode labels and phase gauges."""
from os_photonics import solve
from os_photonics.touchstone import export_snp, read_snp, solve as cascade


def fields(ghz):
    # Matched grids, registered +z into the device. Bounds are assumed here.
    case = dict(task="vectorchannel", wavelength_nm=299792458/ghz,
                spacing_nm=250, count=2, index_grid=[[1.5]*4 for _ in range(3)])
    rows = solve(case)["result"]["modes"]
    return [dict(row, relative_error=.01, n_eff_error=.001) for row in rows]


def example():
    reference = dict(wavelength_nm=1000, spacing_nm=250, source="synthetic PEC reference",
                     channels=["x", "y"], port_ids=["end", "end"],
                     reference_planes_nm=[0, 0], modes=fields(299792.458))
    # The device solver reports channel y first with a +i incident phase
    # and its time reverse as outgoing. Undoing this changes the y return sign.
    y, x = fields(300000)[::-1]
    y["fields"] = {key: [[[-b, a] for a, b in row] for row in grid]
                   for key, grid in y["fields"].items()}
    first = dict(frequency_Hz="300e12", source="synthetic swapped modes", modes=[y, x],
                 port_ids=["end", "end"])
    ambiguous = dict(frequency_Hz="299e12", source="synthetic index overlap",
                     modes=[dict(m, n_eff_error=.1) for m in fields(299000)], port_ids=["end", "end"])
    tracking = dict(reference=reference, error_source="illustrative deterministic bounds",
                    samples=[first, ambiguous])
    common = dict(kind="synthetic", reference_planes_nm=[0, 0], phase="exp(-iwt)",
                  basis="orthogonal_power_waves", power_unit="W")
    device = dict(common, source="synthetic modal reflector", channels=["a", "b"], tracking=tracking,
                  text="# GHz S RI R 50\n"+"".join(f"{f} .5 0 0 0 0 0 -.25 0\n"
                                                 for f in (298000, 299000, 300000)))
    lead = dict(common, source="synthetic matched continuation", channels=["in", "out"],
                text="# GHz S RI R 50\n"+"".join(f"{f} 0 0 1 0 1 0 0 0\n"
                                               for f in (298000, 299000, 300000)))
    return dict(components=[device, lead], links=[dict(channels=["y", "in"], through=[1, 0],
                                                     source="synthetic splice")],
                incident=[[0, 0], [2, 0]])


if __name__ == "__main__":
    report = cascade(**example())
    print(report["status"], report["uncovered"])
    table = read_snp(**export_snp(report))
    print(table["channels"], table["samples"][0]["S"])
    print("Output W", sum(abs(complex(*x))**2 for x in report["samples"][0]["outgoing"]))

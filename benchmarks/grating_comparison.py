"""Compare discrete diffraction powers inside a finite transmission cone.

Run with the installed os_photonics package. All material data are synthetic.
"""

import json
import math

from os_photonics import solve


GEOMETRY = dict(
    wavelength_nm=532, period_nm=700, thickness_nm=100, angle_deg=12,
    incident_n=1.0, substrate_n=1.3,
)
NA = 0.8
POWER_W = 1.0
SX = GEOMETRY["incident_n"] * math.sin(math.radians(GEOMETRY["angle_deg"]))
STEP = GEOMETRY["wavelength_nm"] / GEOMETRY["period_nm"]
EDGE_NA = abs(SX - STEP)
EDGE_OFFSET = 1e-6


def requests(polarization):
    basis, task = {"TE": ([0, 1], "grating"), "TM": ([1, 0], "tm")}[polarization]
    stripe = dict(GEOMETRY, task=task, fill=1 / 3, ridge_n=1.5, groove_n=1.0)
    lattice = dict(GEOMETRY, task="lattice", indices=[[1, 1.5, 1]], polarization=basis)
    cases = [
        dict(lattice, harmonics=m, slices=n)
        for m, n in [(1, 32), (2, 32), (2, 64)]
    ]
    cases.extend(
        dict(stripe, harmonics=m, slices=n)
        for m, n in [(2, 64), (8, 128), (12, 128), (12, 256)]
    )
    cases.append(dict(task="collect", device=cases[0], side="transmission",
                      axis=[0, 0, 1], na=NA, power_W=POWER_W))
    return cases


def near(actual, expected, tolerance, label):
    if not abs(actual - expected) <= tolerance:
        raise ValueError(f"{label} expected {expected} ± {tolerance}, got {actual}")


def integrate(record):
    case, result = record["input"], record["result"]
    propagating = {}
    for order in result["orders"]:
        if order["q_back"][0] <= 0:
            continue
        m, n = order["m"], order.get("n", 0)
        if "kxy_over_k0" in order:
            x, y = order["kxy_over_k0"]
        else:
            x, y = order["kx_over_k0"], 0.0
        near(x, SX + m * STEP, 1e-12, "signed x direction")
        near(y, n * STEP, 1e-12, "signed y direction")
        # For a +z cone, n_substrate sin(theta) = |K_parallel|/k0.
        propagating[m, n] = (math.hypot(x, y), POWER_W * order["T"])

    def within(na):
        return math.fsum(w for radial, w in propagating.values() if radial <= na)

    # Invariance along y leaves exactly m=-1,0,+1 propagating with n=0.
    if {m for m, n in propagating if n == 0} != {-1, 0, 1}:
        raise ValueError("Missing or unexpected propagating stripe order")
    transverse = math.fsum(abs(w) for (_, n), (_, w) in propagating.items() if n)
    near(transverse, 0, 1e-12, "power outside invariant plane")
    near(within(GEOMETRY["substrate_n"]), POWER_W * result["T"], 1e-11, "total T")
    near(result["balance_error"], 0, 1e-9, "device power balance")
    accepted = within(NA)
    below, above = within(EDGE_NA - EDGE_OFFSET), within(EDGE_NA + EDGE_OFFSET)
    near(accepted, propagating[-1, 0][1] + propagating[0, 0][1], 1e-12, "cone sum")
    near(above - below, propagating[-1, 0][1], 1e-12, "aperture step")
    return dict(task=case["task"], harmonics=case["harmonics"], slices=case["slices"],
                collected_W=accepted, transmitted_W=POWER_W * result["T"],
                below_edge_W=below, above_edge_W=above, jump_W=above - below,
                power_outside_plane_W=transverse, balance_error=result["balance_error"],
                warnings=result.get("warnings", []))


def benchmark(polarization):
    records = solve(requests(polarization))
    rows = [integrate(record) for record in records[:-1]]
    low, lateral, fine, matched, ref_low, ref_mid, ref = rows
    aperture = records[-1]["result"]
    near(aperture["collected_W"], low["collected_W"], 1e-12, "collect API")
    near(aperture["collection_balance_W"], 0, 1e-12, "collect balance")
    near(fine["collected_W"], matched["collected_W"], 1e-4, "matched basis")
    for row in rows:
        row["collected_minus_reference_W"] = row["collected_W"] - ref["collected_W"]
        row["jump_minus_reference_W"] = row["jump_W"] - ref["jump_W"]

    def change(a, b):
        return abs(b["collected_W"] - a["collected_W"])

    return dict(grids=rows, lattice_fourier_change_W=change(low, lateral),
                lattice_axial_change_W=change(lateral, fine),
                matched_basis_change_W=change(fine, matched),
                reference_fourier_change_W=change(ref_low, ref_mid),
                reference_axial_change_W=change(ref_mid, ref))


if __name__ == "__main__":
    print(json.dumps(dict(
        source="synthetic", geometry=GEOMETRY, ridge_n=1.5, groove_n=1.0,
        fill=1 / 3, axis=[0, 0, 1], power_W=POWER_W, na=NA,
        edge_na=EDGE_NA, edge_offset=EDGE_OFFSET,
        TE=benchmark("TE"), TM=benchmark("TM"),
    ), allow_nan=False, indent=2))

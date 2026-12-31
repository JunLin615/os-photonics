"""Synthetic cylindrical line sensor. Compare sampling and periodic window separately."""
import argparse
import json
import math
from os_photonics import archive
from os_photonics.study import replay


def camera(width, pitch):
    # Put the optical axis at the midpoint of the cell edges.
    count = width//pitch
    center = (count-1)*pitch/2
    x_nm = [i*pitch-center for i in range(count)]
    def mode(wave, power, focal):
        # Incident curved wavefront, periodic along y. Flux is per 200 nm strip.
        def field(x):
            phase = -math.pi*x*x/(wave*focal)
            a = math.exp(-(x/2200)**2)
            return [a*math.cos(phase), a*math.sin(phase)]
        return dict(id=str(wave), wavelength_nm=wave, power_W=power,
                    ey=[[field(x) for x in x_nm]], ex=[[[0, 0]]*count])

    material = dict(source="synthetic", samples=[[450, 1.55, 0], [700, 1.50, 0]])
    heights = [100+55*math.cos(2*math.pi*x/8000) for x in x_nm]
    pattern = dict(stacks=[[dict(n=material, thickness_nm=d)] for d in heights+[155]],
                   labels=[list(range(count))])
    pixels = dict(shape=[1,9], pitch_nm=[500,200], active_nm=[460,200], center_nm=[center,0])
    return dict(source="synthetic periodic strip", dx_nm=pitch, dy_nm=200,
                modes=[mode(500, 1e-3, 20000), mode(650, 2e-3, 21000)],
                steps=[dict(film_map=pattern, gap_nm=15000, save=True, detector=pixels),
                       dict(gap_nm=5000, detector=pixels), dict(gap_nm=5000, detector=pixels)])


def sweep():
    for name, width, pitch in [("base", 12000, 200), ("fine", 12000, 150),
                               ("wide", 18000, 150)]:
        yield dict(id=name, request=dict(utility="screen_power", arguments=camera(width, pitch)),
                   paths=[["planes", i, "pixel_W", 0] for i in range(3)])


def report(filename):
    results = {}
    for row in archive.index(filename)["entries"]:
        if not row["ok"] or row["status"] != "covered":
            raise ValueError(row)
        pixels = [item["value"] for item in row["selected"]]
        results[row["id"]] = dict(center_W=[plane[4] for plane in pixels],
                                  active_W=[math.fsum(plane) for plane in pixels])
    power = results["wide"]["center_W"]
    i = power.index(max(power))
    full = archive.read(filename, "wide")
    return dict(results=results, selected_z_nm=full["result"]["planes"][i]["z_nm"],
                center_changes_W={kind: [a-b for a, b in zip(results[left]["center_W"],
                                                             results[right]["center_W"])]
                                  for kind, left, right in (("pitch", "fine", "base"),
                                                            ("window", "wide", "fine"))},
                replay=replay(full, atol=0, rtol=0)["matches"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("filename")
    args = parser.parse_args()
    archive.write(args.filename, sweep(), source="synthetic two-line camera")
    print(json.dumps(report(args.filename), indent=2))

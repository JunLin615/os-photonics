"""Synthetic Fresnel streaming check. tracemalloc excludes Node and native allocations."""
from pathlib import Path
from tempfile import TemporaryDirectory
import tracemalloc
from os_photonics import result_pages

for n in (256, 4096):
    with TemporaryDirectory() as tmp:
        path = Path(tmp)/"run"
        tracemalloc.start()
        stats = result_pages.write(
            path, source="synthetic", page_size=64, stack=dict(substrate_n=1.5, layers=[]),
            rays=(dict(band="probe", angle_deg=0, point_m=[0,0,0], power_W=1/n,
                       wavelength_nm=500+i/n*100, polarization="s") for i in range(n)))
        peak = tracemalloc.get_traced_memory()[1]
        tracemalloc.stop()
        assert abs(stats["summary"]["bands"]["probe"]["reflected_W"]-.04) < 1e-14
        replay = result_pages.replay(path, n-1)
        assert replay["pages"] == 1 and not replay["changed"]
        print(n, stats["bytes"], peak, replay)

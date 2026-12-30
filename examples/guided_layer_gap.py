"""Layer mean versus local through-thickness temperature."""
from guided_smooth import setup, run
from os_photonics.guided_layer_gap import layer_gap


if __name__ == "__main__":
    for ratio in (.1, .5):
        spec = setup(ratio, 128, 3)
        row = run(spec, 4096)
        out = layer_gap(**spec, modes=4096, power_W=row["power_W"], radius_K=.01,
                        phases=512, pump_strip=.1, intervals=8192)
        print(ratio, out, flush=True)

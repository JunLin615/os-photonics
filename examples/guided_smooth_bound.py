"""All-order periodic residual of a smooth temperature center."""
from guided_smooth import run, setup
from os_photonics.guided_smooth import smooth_bound


if __name__ == "__main__":
    for n, modes in ((16, 1024), (64, 2048), (128, 4096)):
        for ratio in (.1, .5):
            spec = setup(ratio, n, 3)
            row = run(spec, modes)
            print(n, modes, ratio, smooth_bound(**spec, modes=modes, power_W=row["power_W"],
                  radius_K=.01, phases=512, pump_strip=.1, intervals=8192), flush=True)

from os_photonics.top_bias import split

for mode in ((0, 0), (1, 0), (2, 1)):
    errors = []
    for n in (16, 32, 64):
        row = split(points_m=[[.5/n, .5/n, .5+.5/n]], power_W=[1],
                    length_m=1, conductivity_W_mK=1, mode=mode, cells=n)
        err = row["discrete_K"]-row["centers_K"]
        if mode == (0, 0):
            assert err == row["leading_K"] == 0
        else:
            errors.append(abs(err-row["leading_K"]))
    if errors:
        assert errors[0] > 10*errors[1] > 100*errors[2]

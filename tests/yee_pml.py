"""Compare matched layers to a thick reference and infinite lattice."""
import runpy
from pathlib import Path
import numpy as np

helpers = runpy.run_path(str(Path(__file__).with_name("yee3d_open.py")))
pulse,signal = helpers["pulse"],helpers["signal"]
ref = signal(pulse(14,method="pml"))
for n in (3,7):
    for method in ("graded","pml"):
        r = pulse(n,method=method)
        error = np.linalg.norm(signal(r)-ref)/np.linalg.norm(ref)
        print(n,method,error,r["balance_J"]/r["work_J"])
        assert abs(r["balance_J"])<1e-12*r["work_J"]
        if method=="graded":
            baseline = error
        else:
            assert error<baseline
            assert r["absorber_J"]>r["dissipated_J"]>0
            np.testing.assert_allclose(signal(pulse(n,method=method,block_x=6)),signal(r),
                                       rtol=1e-14,atol=0)
for steps in (200,400):
    r = pulse(9,steps,method="pml",wavelengths_nm=[420,600])
    differences = np.array([x["relative_l2"] for x in r["spectrum"]])
    print(steps,differences)
    if steps==200:
        short = differences
    else:
        assert np.all(differences<short) and max(differences)<.003

restart = runpy.run_path(str(Path(__file__).with_name("yee_restart.py")))
case = restart["request"]
restart["verify"](dict(case,block_x=3,absorber=dict(case["absorber"],method="pml")))

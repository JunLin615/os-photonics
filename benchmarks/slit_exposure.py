"""Train once on the installed count example before acquiring the six holdouts."""
from os_photonics.slit_exposure import design
from os_photonics.utilities import guide
from slit_commands import challenge

if __name__=="__main__":
    pilot = guide("slit_counter")["example"]
    pilot["slit"]["residual_phases"] = 64
    report = design(pilot,88.2e12,1e11,3e13)
    print(report)
    challenge(False,True,report["exposure"])

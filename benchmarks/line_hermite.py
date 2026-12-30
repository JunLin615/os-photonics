"""A third derivative test for centroid and RMS bounds. #1110 comment 8231957657."""
from decimal import Decimal
from pathlib import Path
import json
import sys
from flint import ctx
from os_photonics.line_band import averages, hermite

sys.path.insert(0, str(Path(__file__).resolve().parent))
from line_band import status


def rows():
    path = Path(__file__).resolve().parents[1]/"examples/isopower.json"
    for i, pair in enumerate(json.loads(path.read_text())):
        for dispersion in (False, True):
            config = dict(pair["light"], half_nm=".05", centroid_half_nm=".0002", disk_nm=".3",
                          core_per_nm=["-.0001", ".00001"] if dispersion else [0, 0],
                          edge_per_nm=["-.00015", "-.00001"] if dispersion else [0, 0],
                          offset_rad=".1", slopes_rad_nm=[6], count=16, polynomial=True)
            del config["counter"]
            inputs = [dict(config, **model) for model in pair["models"]]
            data = [averages(**args)[0] for args in inputs]
            for width in (".018", ".019", ".020", ".021"):
                rms = str(Decimal(width)/Decimal(".05"))
                results = [hermite(coefficients_N=r["coefficients_N"], remainder_N=r["remainder_N"],
                                   mean_limit=".004", rms_limit=rms) for r in data]
                case = dict(pair=i, dispersion=dispersion, inputs=inputs, data=data, results=results,
                            rms_nm=width, decision="unresolved")
                if all(r["status"] == "bounded" for r in results):
                    for r in results:
                        assert all(r["force_N"].contains(w["force_N"]) for w in r["witnesses"])
                    case.update(decision=status([r["force_N"] for r in results]),
                                examples=[status([w["force_N"] for w in samples])
                                          for samples in zip(*(r["witnesses"] for r in results))])
                yield case


if __name__ == "__main__":
    with ctx.workprec(224):
        for row in rows():
            print(json.dumps(row, default=lambda x: x.str(more=True)), flush=True)

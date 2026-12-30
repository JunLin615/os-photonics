"""Independent replay of gain-calibrated power bounds. #1110 comment 8236170227."""
from fractions import Fraction
import json
import sys
from os_photonics.jones_certificate import verify


if __name__ == "__main__":
    for line in sys.stdin:
        row = json.loads(line)
        certificate = row["certificate"]
        exact = verify(**certificate)
        higher = Fraction(certificate["lower"])+Fraction(row["tolerance"])
        challenge = verify(**dict(certificate, lower=higher))
        print(json.dumps(dict(quantity=row["quantity"], result=exact["status"],
                              challenged=challenge["status"], supported=exact["supported"])))

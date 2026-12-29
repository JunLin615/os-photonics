"""Published optical constants in a hypothetical device. No measured device data."""
import cmath
import json
import math
from pathlib import Path

from os_photonics import session
from detector_redesign import detector_curves, interpolate

TABLE = json.loads(Path(__file__).with_name("oxide_indices.json").read_text(encoding="utf8"))
# Frozen revised_ticks in multiangle.py, incident side first.
TICKS = [203,220,305,435,246,321,229,401,301,361,220,362,290,378,245,346,264,384,280,356,241,366,277,367,242,361,276,384,244,353,250,397,238,301,209,367]


def index_at(m, nm):
    u = nm/1000
    for (a,n,k),(b,x,y) in zip(m["rows_um"],m["rows_um"][1:]):
        if a <= u <= b:
            return complex(n,k) + complex(x-n,y-k)*(u-a)/(b-a)
    raise ValueError("outside film data")


def characteristic(w, angle, pol, ticks=TICKS, cut=None):
    # Propagate unit transmitted tangential fields backwards to the entrance.
    s = math.sin(math.radians(angle))

    def basis(n):
        q = cmath.sqrt(n*n-s*s)
        return q, q if pol == "s" else n*n/q

    entrance, exit_y = basis(1)[1], basis(1.52)[1]
    e, h = 1, exit_y
    for i in reversed(range(len(ticks))):
        q, y = basis(index_at(TABLE["media"][i%2], w))
        phi = q*math.tau*ticks[i]*.25/w
        a, b = cmath.cos(phi), -1j*cmath.sin(phi)
        e, h = a*e+b*h/y, a*h+b*e*y
        if i == cut:
            crossing = (e*h.conjugate()).real
    t = 2*entrance/(entrance*e+h)
    if cut is not None:
        return crossing*abs(t)**2/entrance.real
    return (entrance*e-h)/(entrance*e+h), t


def calculation(run, waves, mode="published"):
    # Evaluate the two spectra once before assembling 36 layers per wavelength.
    models = []
    for m in TABLE["media"]:
        rows = m["rows_um"]
        samples = [[1000*w, n, 0 if mode=="zero_k" else k]
                   for j,(w,n,k) in enumerate(rows)
                   if mode!="sparse" or j%2==0 or j==len(rows)-1]
        models.append(dict(task="materials",material=dict(source=m["source"]+" "+mode,
                            samples=samples), wavelengths_nm=waves))
    spectra = [a["result"]["samples"] for a in run(models)]
    jobs = []
    for j,w in enumerate(waves):
        layers = [dict(thickness_nm=t*.25,n=spectra[i%2][j]["index"]) for i,t in enumerate(TICKS)]
        for pol in ("s","p"):
            device = dict(task="film", wavelength_nm=w, angle_deg=50, polarization=pol,
                          layers=layers, substrate_n=1.52)
            jobs.append(dict(task="select",id=f"{mode} {w} {pol}",request=device,echo=False,
                             paths=[[p] for p in ("r","t","R","T","A")]))
    return [{s["path"][0]:s["value"] for s in r["selected"]} for r in run(jobs)]


def signal(run, mode, step):
    waves = [550+(i+.5)*step for i in range(round(350/step))]
    results = calculation(run,waves,mode)
    curve = detector_curves()
    weights = [w*interpolate(curve["power_W_nm"], w)*interpolate(curve["quantum_efficiency"], w)
               for w in waves for _ in range(2)]
    return sum(x*r["T"] for x,r in zip(weights,results))/sum(weights)


if __name__ == "__main__":
    assert [m["name"] for m in TABLE["media"]] == ["Ta2O5","SiO2"]
    with session() as run:
        tests = [532,550,610,900]
        rows = calculation(run,tests)
        for j,row in enumerate(rows):
            r,t = characteristic(tests[j//2],50,("s","p")[j%2])
            assert abs(complex(*row["r"])-r)<1e-10
            assert abs(complex(*row["t"])-t)<1e-10
            assert abs(row["R"]+row["T"]+row["A"]-1)<1e-10
        pump = rows[1]
        assert .043 < pump["T"] < .045 and .38 < pump["A"] < .39
        counts = {mode:[signal(run,mode,h) for h in (10,5,2.5)]
                  for mode in ("published","zero_k","sparse")}
        assert max(counts["published"]) < .65 < .90 < min(counts["zero_k"])
        print(json.dumps(dict(p_pump=pump, count_fractions=counts)))

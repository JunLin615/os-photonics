"""Partial normalized Mueller spectra to passive incoherent detector current."""
from hashlib import sha256
from math import fsum,hypot

from .finite_aperture import _number
from .partial_mueller import mixed_analyzer,total_return


def _table(text):
    header,*rows = text.splitlines()
    if header.split()!="nm M12 M21 M33 M44 M34 M43".split() or not rows:
        raise ValueError("expected nm and six normalized Mueller entries")
    table = {}
    for row in rows:
        w,*elements = map(float,row.split())
        if not _number(w) or w<=0 or w in table or len(elements)!=6 or not all(map(_number,elements)):
            raise ValueError("duplicate or malformed spectral sample")
        table[w] = elements
    return table


def solve(*,scans,bins,limits_A,receiver_source,calibration_source):
    """Evaluate registered bins at exact incidence and wavelength only."""
    if not scans or not bins or not receiver_source.strip() or not calibration_source.strip():
        raise ValueError("supply scans, exposures, receiver and calibration provenance")
    tables,digests = {},{}
    for scan in scans:
        angle = scan["angle_deg"]
        if (not _number(angle) or not 0<=angle<90 or angle in tables
                or not scan["source"].strip() or not scan["permission"].strip()
                or scan["kind"] not in ("synthetic","measured")):
            raise ValueError("identify one permitted scan per angle")
        tables[angle] = _table(scan["text"])
        digests[str(angle)] = sha256(scan["text"].encode()).hexdigest()
    a,b = limits_A
    if not all(map(_number,(a,b))) or not 0<=a<=b:
        raise ValueError("ordered current limits required")
    rows = {}
    for entry in bins:
        key = entry["id"]
        power = entry["incident_W"]
        lo,hi = entry["responsivity_A_W"]
        q = entry["stokes_quv"]
        p = entry.get("analyzer_quv")
        tv,wing = entry["weight_tv"],entry["wing"]
        lobes = entry["lobes"]
        if (not key.strip() or key in rows or not lobes or not all(map(_number,(power,lo,hi,tv,wing)))
                or power<=0 or not 0<=lo<=hi or not 0<=tv<=1 or not 0<=wing<=1
                or any(len(v)!=3 or not all(map(_number,v)) or hypot(*v)>1
                       for v in ([q] if p is None else [q,p]))):
            raise ValueError("physical receiver bin and normalized Stokes state required")
        samples = []
        for lobe in lobes:
            w,t,g = (lobe[k] for k in ("wavelength_nm","angle_deg","weight"))
            radius = lobe["radius"]
            R = lobe["M11"]
            if (not all(map(_number,(t,w,g))) or not 0<=t<90 or w<=0 or not 0<g<=1
                    or (radius is not None and (not _number(radius) or radius<0))
                    or (R is not None and (not _number(R) or not 0<R<=1))):
                raise ValueError("invalid sample or absolute calibration")
            sample = dict(status="missing",fraction=[0.,1.],weight=g)
            values = tables.get(t,{}).get(w)
            if values is not None:
                args = dict(elements=values,source=calibration_source,stokes_quv=q,radius=radius)
                total = total_return(**args,unpolarized_return=R)
                sample.update(status=total["status"],minimum_l2=total["minimum_l2"])
                if total["status"]=="compatible":
                    norm = total["total_over_M11"]
                    if p is not None:
                        norm = mixed_analyzer(**args,analyzer_quv=p)["power_over_M11"]
                    sample["relative_to_M11"] = norm
                    if R is None:
                        sample["status"] = "missing_absolute"
                    else:
                        cap = total["power_fraction"][1]
                        if R*norm[0]>cap+1e-12:
                            raise ArithmeticError("inconsistent analyzer envelope")
                        sample.update(status="bounded",fraction=[min(cap,R*norm[0]),min(cap,R*norm[1])])
            samples.append(sample)
        if abs(fsum(s["weight"] for s in samples)-1)>1e-12:
            raise ValueError("normalize lobe weights")
        low,high = [fsum(s["fraction"][j]*s["weight"] for s in samples) for j in (0,1)]
        span = max(s["fraction"][1] for s in samples)-min(s["fraction"][0] for s in samples)
        gap = fsum(s["weight"] for s in samples if s["status"]!="bounded")
        rows[key] = dict(samples=samples,uncovered_W_upper=power*(wing+(1-wing)*min(1.,gap+(tv if gap else 0.))),
                         current_A=[power*lo*(1-wing)*max(0.,low-tv*span),
                                    power*hi*(wing+(1-wing)*min(1.,high+tv*span))])
    x,y = [fsum(row["current_A"][j] for row in rows.values()) for j in (0,1)]
    if not all(map(_number,(x,y))):
        raise ArithmeticError("current overflow")
    return dict(scans=scans,sha256=digests,bins=bins,receiver_source=receiver_source,
                calibration_source=calibration_source,limits_A=limits_A,rows=rows,current_A=[x,y],
                status="pass" if a<=x<=y<=b else "fail" if y<a or b<x else "unresolved")

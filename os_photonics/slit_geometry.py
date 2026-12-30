"""Offline #1419 fixed-parameter replay of synthetic direct exposures."""
import json
import sys
from decimal import Decimal,localcontext
from fractions import Fraction
from flint import acb,arb,ctx
from .radial_enclosure import enclose,_complex,_real
from .slit_edge_range import envelope,pixel


def _require(ok):
    if not ok:
        raise ValueError("incomplete or unsupported synthetic slit record")


def _pair(value):
    _require(len(value)==2)
    return _complex(tuple(map(str,value)))


def _gain(pair):
    g = _pair(pair)
    a,b = map(Fraction,map(str,pair))
    _require((a-1)**2+b**2<=Fraction(1,1000)**2)
    return g


def _square(z):
    return z.real*z.real+z.imag*z.imag


def _frame(rows,name,record,y):
    _require(record["reference"]==1 and record["saturated"] is False
             and len(record["counts"])==4)
    rate = _real(str(record["events_per_unit"]))
    _require(rate>0)
    for i,(counts,phase) in enumerate(zip(record["counts"],(1,1j,-1,-1j))):
        _require(len(counts)==2)
        for j,(sign,dark) in enumerate(((1,40),(-1,70))):
            rows.append((f"{name}.{i}.{j}",counts[j],rate*_square(y+sign*phase)/2+dark))


def _meter(rows,name,record,scale,energy):
    lo,hi = map(lambda x:_real(str(x)),record["scale"])
    _require(lo<=scale<=hi and record["duration_ratio"]==10 and all(
        record[k] is True for k in ("matched","unsaturated","poisson","stable_dark")))
    rows.extend([(name,record["count"],scale*energy+80),(name+".dark",record["dark"],arb(800))])


def _score(rows,total):
    _require(len(rows)==total)
    # Same equal-allocation Chernoff inversion as #1399, evaluated at
    # each proposed mean directly. Each group receives alpha = .05/6.
    threshold = arb(240*total).log()
    issues = []
    for name,n,mu in rows:
        _require(type(n) is int and n>=0 and mu>0 and mu.is_finite())
        cost = mu-n+n*(arb(n)/mu).log() if n else mu
        if not cost<=threshold:
            issues.append(dict(frame=name,count=n,mean=str(mu),deviance=str(cost),
                               status="outside" if cost>threshold else "unresolved"))
    return dict(total=total,passed=total-len(issues),issues=issues)


def _pilots(rows,name,pilot,bins):
    _require(len(bins)==4 and len(pilot)==3)
    moments = [acb(0)]*3
    slope = acb(0,".35")
    for j,z in enumerate(bins):
        t = arb(2*j-3)/4
        # Integrals of shifted P0, P1, P2 against (1+slope*u) du/2,
        # where the full-pixel coordinate is t+u/4.
        basis = [1,t+slope/12,(3*t*t-1+arb(1)/16)/2+slope*t/4]
        for k,b in enumerate(basis):
            phase = arb(".61")+arb(".83")*k
            error = arb(".8")*arb(MASKS[k])*acb(0,phase).exp()
            moments[k] += z*(b+error)
    for k,v in enumerate(moments):
        _frame(rows,f"{name}.pilot{k}",pilot[k],v)
    return 4*sum(map(_square,bins))*(1+_square(slope)/3)


MASKS = ("2e-7","1e-4","1e-3")


def _compare(fields,name,predicted,gain,observed):
    error = abs(predicted-gain*observed)
    limit = arb(".0000999")
    fields.append(dict(id=name,error=str(error),status="within" if error<=limit else
                       "outside" if error>limit else "unresolved"))


def _visible(rows,fields,prefix,scan,values,counter,model,weights,angles,shift,half,gain):
    _require(scan["wavelength_nm"]==532 and scan["irradiance_W_m2"]==1000
             and scan["half_deg"]==.5 and len(values)==len(scan["pilots"])==9
             and [r["angle_deg"] for r in scan["readings"]]==angles)
    drive = scan["drive"]
    for record in (scan,drive):
        _require(all(record[k] is True for k in
                     ("matched","independent_poisson","stationary","ideal_steps")))
    _require(drive["transfer"]==1e-6)
    anchor = arb(".87")*acb(0,"-.15").exp()
    _frame(rows,prefix+".forward",drive["forward"],anchor)
    _frame(rows,prefix+".reverse",drive["reverse"],anchor*counter)
    monitor = scan["mask_monitor"]
    _require(monitor["common_masks"] is True and len(monitor["frames"])==3
             and monitor["transfer"]==[5e-8]*3)
    for k,item in enumerate(monitor["frames"]):
        mismatch = arb(".8")*arb(MASKS[k])-arb("4e-8")
        _meter(rows,f"{prefix}.mask{k}",item,10000008000000000,mismatch*mismatch)
    for i,angle in enumerate(angles):
        pilot = scan["pilots"][i]
        _require(pilot["angle_deg"]==angle and len(values[i])==len(weights[i])==2)
        for j,key in enumerate(("S1","S2")):
            label = f"{prefix}.{i}.{key}"
            y = _pair(values[i][j])
            bins = weights[i][j]
            _frame(rows,label,scan["readings"][i][key],y)
            energy = _pilots(rows,label,pilot[key],list(map(_pair,bins)))
            _meter(rows,label+".energy",pilot[key+"_power"],10**13,energy)
            points,_ = pixel(model,channel=key,center_deg=str(Decimal(str(angle))+shift),
                             half_deg=str(half),center_error_deg=0,half_error_deg=0,
                             weights=[tuple(map(str,z)) for z in bins],slope=(0,".35"))
            _compare(fields,label,points[0],gain,y)


def _rings(rows,fields,prefix,ring,values,model,edges,gain):
    _require(len(values)==2 and len(ring["legendre"])==1 and ring["annuli_deg"]==[[4,10]]*2)
    for j,key in enumerate(("forward","backward")):
        label = prefix+"."+key
        port = ring[key]
        _require(port["input"]==[1,0])
        h = arb(83+4*j)/100*acb(0,arb(21-35*j)/100).exp()
        blank = arb(28+2*j)/100*acb(0,arb(57+83*j)/100).exp()
        linear = (".35",".12") if not j else ("-.35","-.12")
        p,q = _pair(linear),acb(0,".11")
        y = _pair(values[j])
        for tag,v in (("blank",0),("pilot",1),("signal",y)):
            _frame(rows,label+"."+tag,port[tag],blank+h*v)
        _frame(rows,label+".ramp",ring["ramps"][key],blank+h*p/3)
        _frame(rows,label+".P2",ring["legendre"][0][key],blank+h*q/5)
        energy = _square(h)*(1+_square(p)/3+_square(q)/5)
        _meter(rows,label+".energy",ring["annular_power"][key],100000080000000,energy)
        points,_ = envelope(model,limits_deg=tuple(map(str,edges[j])),errors_deg=(0,0),
                            sign=(-1)**j,linear=linear,quadratic=(0,".11"))
        _compare(fields,label,points[0],gain,y)


def replay(*,source,radius_nm,index,center_shift_deg,half_change_deg,annuli_deg,
           visible_gain,annular_gain,weights,exposures):
    """Test one candidate, no search. Only the four synthetic direct exposures."""
    with ctx.workprec(224),localcontext() as context:
        context.prec = 100
        _require(isinstance(source,str) and source.startswith("synthetic")
                 and len(exposures)==4 and len(annuli_deg)==2 and len(weights)==9)
        _require(abs(Fraction(radius_nm)-Fraction("142.08"))<=Fraction(".02"))
        n,k = map(Fraction,index)
        _require((n-Fraction("1.5"))**2+(k-Fraction(".01"))**2<=Fraction(".0001414213562373095")**2)
        shift,change = map(Decimal,map(str,(center_shift_deg,half_change_deg)))
        _require(max(abs(shift),abs(change))<=Decimal(".01"))
        for edges in annuli_deg:
            _require(len(edges)==2 and all(abs(Decimal(str(x))-y)<=Decimal(".01")
                                           for x,y in zip(edges,(4,10))))
        visible,annular = _gain(visible_gain),_gain(annular_gain)
        angles = [r["angle_deg"] for r in exposures[0]["scan"]["readings"]]
        _require(len(angles)==9 and all(a<b for a,b in zip(angles,angles[1:])))
        v,r,fields = [],[],[]
        for i,item in enumerate(exposures):
            _require(all(row["alpha"]==.05/24 for row in (item["scan"],item["ring"])))
            counter = tuple(map(str,item["counter"]))
            model = enclose(radius_nm=radius_nm,wavelength_nm=532,core=index,edge=index,
                            counter=counter,irradiance_W_m2=1000,order=10,steps=20,degree=64,bits=224)
            _visible(v,fields,f"visible.{i}",item["scan"],item["visible"],_pair(counter),
                     model,weights,angles,shift,Decimal(".5")+change,visible)
            _rings(r,fields,f"annular.{i}",item["ring"],item["annular"],model,annuli_deg,annular)
        a,b = _score(v,2536),_score(r,336)
        statuses = {s["status"] for s in fields+a["issues"]+b["issues"]}
        status = "outside" if "outside" in statuses else "unresolved" if "unresolved" in statuses else "within"
        return dict(source=source,status=status,fields=fields,visible=a,annular=b)


if __name__=="__main__":
    json.dump(replay(**json.load(sys.stdin)),sys.stdout,allow_nan=False)

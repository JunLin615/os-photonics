"""Registered 45-degree transfer check. Data credit and scope in docs/res2.md."""
from pathlib import Path
from runpy import run_path
import sys
from os_photonics.partial_mueller import axis_test, axis_holdout


if __name__=="__main__":
    base = Path(__file__)
    tools = run_path(str(base.with_name("res2.py")))
    def measured(angle):
        path = base.with_name("res2_s5.txt" if angle==30 else "res2_s5_45.txt")
        data = path.read_bytes()
        if len(sys.argv)>1 and tools["extract"](Path(sys.argv[1]),angle)!=data:
            raise ValueError("measurement extract changed")
        list(tools["replay"](data))
        return [list(map(float,r.split()[1:])) for r in data.splitlines()[1:]]

    source = "Tomasz J. Antosiewicz, Zenodo 6205431, sample 5 o1 600–604 nm"
    training_rows = measured(30)
    training = axis_test(spectra=training_rows,source=source+" 30 deg",axis_limit_deg=5)
    angles = training["jones_witness"]["angles_deg"]
    error = training["jones_entry"][1]
    assert abs(error-.000766673454)<1e-11
    print("Frozen angles and training benchmark",angles,error)
    holdout = measured(45)
    test = axis_holdout(spectra=holdout,source=source+" 45 deg",frozen_deg=angles,
                        training_error=error)
    for nm,(data,result) in enumerate(zip(holdout,test["rows"]),600):
        replay = result["witness"]["elements"]
        assert max(abs(a-b) for a,b in zip(data,replay))<=result["jones_entry"][1]
        print("Held incidence",nm,result["residuals"],result["required_pair_error"],
              result["pair_exceeds"],result["jones_entry"])

    assert [r["pair_exceeds"] for r in test["rows"]]==[
        [i!=2,False] for i in range(5)]
    expected = [.001189928070,.001297208468,.000674641904,.000876543860,.001113478697]
    for row,value in zip(test["rows"],expected):
        assert abs(row["jones_entry"][1]-value)<2e-12

    from os_photonics.partial_mueller import axis_bands
    inputs = [[r[0],r[4]] for r in holdout]
    q = dict(training=training_rows,predictors=inputs,source=source,axis_limit_deg=5.)
    for eps,outside in [(error,[600,601,603,604]),(.0008,[600,604]),(.00085,[])]:
        bands = axis_bands(**q,training_error=eps)
        def missed(key,j):
            return [i for i,(row,b) in enumerate(zip(holdout,bands["rows"]),600)
                    if not b[key][0]<=row[j]<=b[key][1]]
        assert missed("M21",1)==outside and not missed("M43",5)
        print("Training-only bands",eps,bands["ratio"],outside)
    assert axis_bands(**q,training_error=.0005)["status"]=="incompatible_training"
    unconstrained = axis_bands(training=[[0.]*6],predictors=[[.5,-.5]],source="zero",
                               axis_limit_deg=30.,training_error=0.)
    for limits in unconstrained["rows"][0].values():
        assert abs(limits[0]-.25)<1e-11 and abs(limits[1]-1)<1e-11

    # Post-hoc systematic sensitivity. Never change the frozen angles.
    from os_photonics.partial_mueller import axis_bias
    from math import cos,radians
    combined = training_rows+holdout
    params = dict(spectra=combined,source=source,frozen_deg=angles,entry_error=error)
    small = axis_bias(**params,bias_limit=.0004)
    large = axis_bias(**params,bias_limit=.0005)
    assert small["status"]=="excluded" and large["status"]=="not_excluded"
    assert abs(large["pair_12_21"]["minimum_bias"]-.000423254616)<1e-12
    assert abs(large["pair_12_21"]["scatter_floor"]-.000507326211)<1e-12
    x,y = [cos(radians(2*v)) for v in angles]
    i,j,k,l = large["bias_12_21_34_43"]
    assert max(map(abs,(i,j,k,l)))<=.0005
    for a,b,c,d,e,f in combined:
        assert abs((a-i)*y-(b-j)*x)<=(x+y)*error
        assert abs((e-k)*x+(f-l)*y)<=(x+y)*error
    impossible = axis_bias(**dict(params,entry_error=.0005),bias_limit=1.)
    assert impossible["pair_12_21"]["minimum_bias"] is None
    print("Shared offset sensitivity",large["pair_12_21"],large["pair_34_43"])

    from os_photonics.partial_mueller import physical_bias
    from os_photonics.reflected_mueller import rotate
    from math import hypot
    for budget,expected in [(.0005,"excluded"),(.0008,"witness")]:
        out = physical_bias(**params,bias_limit=budget)
        assert out["status"]==expected
        offset = out["witness"]["offsets"]
        assert max(map(abs,offset))<=budget
        def prediction(d,f,r):
            m = rotate([[1,d,0,0],[d,1,0,0],[0,0,r,f],[0,0,-f,r]],*angles)
            return [m[0][1],m[1][0],m[2][2],m[3][3],m[2][3],m[3][2]]
        for z,row in zip(out["witness"]["diagonal"],combined):
            assert hypot(*z)<=1+1e-12
            assert max(abs(a-b-c) for a,b,c in zip(row,prediction(*z),offset))<=out["physical_entry"][1]
        if expected=="excluded":
            # Evaluate the dual with independent full-matrix rotation probes.
            base = prediction(0,0,0)
            probes = [prediction(1,0,0),prediction(0,1,0),prediction(0,0,1)]
            dual = out["dual"]
            assert abs(sum(abs(x) for line in dual for x in line)-1)<1e-10
            margin = -budget*sum(abs(sum(col)) for col in zip(*dual))
            for row,coeff in zip(combined,dual):
                def linear(v):
                    return sum(c*(w-b) for c,w,b in zip(coeff,v,base))
                margin += linear(row)-hypot(*map(linear,probes))
            assert margin>error
        print("Physical bias",budget,out["status"],out["physical_entry"],offset)

    # Post-hoc analysis of each incidence independently. No absolute
    # registration prior. The ±1° reference below is entirely synthetic.
    from math import sin
    from os_photonics.analyzer_axis import compare as calibrate
    from os_photonics.relative_frames import compare as screen
    delta = sin(radians(2))/2
    reference = calibrate(source="hypothetical linear reference",contrast=[1,1],readings=[
        dict(analyzer_deg=0,reference_deg=0,share=[.99,1],split="fit"),
        dict(analyzer_deg=45,reference_deg=0,share=[.5-delta,.5+delta],split="fit"),
        dict(analyzer_deg=90,reference_deg=0,share=[0,.01],split="holdout")])
    assert reference["status"]=="not_excluded" and reference["absolute_deg"]==[[-90,90]]
    relative = reference["relative_deg"]
    assert len(relative)==1 and max(abs(relative[0][i]-x) for i,x in enumerate((-1,1)))<1e-10
    for angle,rows,expected in [(30,training_rows,(2.587090,11.717275)),
                                (45,holdout,(1.486549,7.955487))]:
        config = dict(source=source+f" {angle} deg, hypothetical relative calibration",
                      spectra=rows,entry_error=error)
        result = screen(**config,relative_deg=relative)
        assert result["status"]=="excluded" and result["reason"]=="relative calibration"
        assert screen(**config)["status"]=="not_excluded"
        interval = result["relative_outer_deg"][1]
        assert max(abs(a-b) for a,b in zip(interval,expected))<1e-6
        if angle==30:
            assert interval[0]<=abs(angles[0]-angles[1])<=interval[1]
        print("Post-hoc relative roll",angle,result)
    assert screen(source=source,spectra=combined,entry_error=error)["reason"]=="no common frame ratio"

    # Exact arithmetic controls. Opposite rolls can leave a half-wave
    # row identically unchanged. It must not force zero relative roll.
    for sample,want in [([[.6,.3,.32,.64,.24,-.48]],30),
                        ([[.4,.4,-.25,0,0,0],[0,0,-1,-1,0,0]],30)]:
        trial = screen(source="synthetic",spectra=sample,entry_error=0)
        assert trial["status"]=="not_excluded"
        assert max(abs(x-want) for x in trial["relative_outer_deg"][1])<1e-9
    assert screen(source="synthetic",spectra=[[0]*6],entry_error=0)["status"]=="unresolved"

    # A necessary relative roll interval need not admit a common mixture.
    # These are post-hoc hypothetical crossed-reference intervals.
    from fractions import Fraction
    from math import asin,degrees,sqrt
    from os_photonics.relative_frames import compatible
    for incidence,rows,rejected,index in [(30,training_rows,[.035,.04],0),
                                           (45,holdout,[.018,.019],1)]:
        inputs = dict(source=source+f" {incidence} deg, synthetic crossed reference",
                      spectra=rows,entry_error=error)
        bad = compatible(**inputs,crossed_reference=rejected)
        assert bad["status"]=="excluded" and bad["reason"]=="no shared physical mixture"
        limits = bad["relative_outer_deg"][1]
        assert all(limits[0]<degrees(asin(sqrt(t)))<limits[1] for t in rejected)
        # Direct two-wavelength contradiction. Row 603 caps y/x. Hence
        # y² <= (1-t) y/x, bounding the intrinsic squared degree below.
        ratio_cap = (abs(rows[3][4])+error)/(abs(rows[3][5])-error)
        y2 = ratio_cap*(1-rejected[0])
        b,d,e = [abs(rows[index][j])-error for j in (1,3,4)]
        assert min(b,d,e)>0
        required = (b*b+e*e)/y2+d*d
        assert required>1
        ok = compatible(**inputs,crossed_reference=[.005,.01])
        assert ok["status"]=="witness"
        w = ok["witness"]
        r,t,p = (Fraction(w[k]) for k in ("ratio","crossed","product"))
        h = 1-2*t-p
        assert Fraction(5,1000)<=t<=Fraction(1,100)
        assert 0<p<=min(r,1/r) and h*h==(1-p/r)*(1-r*p)
        for sample,model in zip(rows,w["models"]):
            a,b,z = map(Fraction,model["projected"])
            assert r*(a*a+b*b)<=p*(1-z*z)
            calculated = [a,r*a,h+p*z,z,r*b,-b]
            assert max(abs(x-Fraction(str(y))) for x,y in zip(calculated,sample))<=Fraction(str(error))
        print("Common mixtures",incidence,w["angles_deg"],"excluded",rejected,required)
    pending = compatible(**inputs,crossed_reference=[0,1],boxes=1)
    assert pending["status"]=="unresolved" and pending["reason"]=="search budget"
    common = compatible(source="synthetic",spectra=[[.2,.2,.75,0,0,0]],
                        entry_error=0,crossed_reference=[0,0])
    assert common["status"]=="witness" and common["witness"]["product"]=="1/4"

    # Quantify post-hoc transfer cost. Target data now enter the choice
    # of frames. Keep the original test above separate and unchanged.
    from os_photonics.frame_transfer import transfer
    params = dict(source=source+" 30 to 45 deg, hypothetical crossed reference",
                  training=training_rows,targets=holdout,training_error=error)
    frozen = sin(radians(angles[0]-angles[1]))**2
    # Independent two-pair certificate with no absolute angle assumption.
    budget = Fraction(str(error))
    cap = (Fraction(".045364")+budget)/(Fraction(".046988")-budget)
    minimum = (Fraction(".286593")-cap*Fraction(".284774"))/(1+cap)
    assert minimum>budget
    # Additional direct contradiction at the pair floor. At 601 nm the
    # stronger terms use M21 and M43 on different port projections.
    ratio_min = (Fraction(".119510")-budget)/(Fraction(".118210")+budget)
    b,d,f = (Fraction(z)-minimum for z in (".286167",".954276",".090419"))
    assert (b*b/cap+ratio_min*f*f)/Fraction(".974")+d*d>1
    for reference,target in [([0,1],None),([.005,.01],None),
                             ([.026,.03],.0012192507),([frozen,frozen],.001297208468)]:
        out = transfer(**params,crossed_reference=reference)
        assert out["status"]=="bounded" and out["pair_driver"]==dict(index=0,pair="M12,M21")
        lo,hi = map(Fraction,out["target_entry_exact"])
        assert hi-lo<Fraction(1,10**10)
        if target is None:
            assert lo==hi==minimum and out["pair_floor"]>out["power_floor"]
        else:
            assert out["power_index"]==1 and out["power_floor"]>out["pair_floor"]
            assert abs(float(lo)-target)<1e-10
        w = out["witness"]
        assert max(map(abs,w["angles_deg"]))<=5
        r,t,p = (Fraction(w[k]) for k in ("ratio","crossed","product"))
        assert Fraction(str(reference[0]))<=t<=Fraction(str(reference[1]))
        h = 1-2*t-p
        assert 0<p<=min(r,1/r) and h*h==(1-p/r)*(1-r*p)
        assert len(w["models"])==len(combined)
        for i,(sample,model) in enumerate(zip(combined,w["models"])):
            a,b,z = map(Fraction,model["projected"])
            assert r*(a*a+b*b)<=p*(1-z*z)
            calculated = [a,r*a,h+p*z,z,r*b,-b]
            residual = max(abs(x-Fraction(str(y))) for x,y in zip(calculated,sample))
            assert residual<=(budget if i<len(training_rows) else hi)
        print("Post-hoc transfer",reference,out["target_entry"],w["angles_deg"])
    assert transfer(**params,crossed_reference=[0,0])["status"]=="training_excluded"
    assert transfer(**params,crossed_reference=[0,1],boxes=1)["status"]=="training_unresolved"
    assert sum(row["jones_entry"][1]<=error for row in test["rows"])==1

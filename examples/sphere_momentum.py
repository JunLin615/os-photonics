"""Volume-matched synthetic scatterer compared with Mie momentum in vacuum."""
from itertools import product
from math import pi
from os_photonics import session


def mesh(count,basis,radius=80):
    center = (count-1)/2
    points = [p for p in product(range(count),repeat=3)
              if sum((x-center)**2 for x in p)<=(count/2)**2]
    pitch = radius*(4*pi/(3*len(points)))**(1/3)
    return dict(task="cubewave",basis=basis,nodes=4,pitch_nm=pitch,
                origin_nm=[-center*pitch]*3,
                cells=[dict(ijk=list(p),n=[1.5,.01]) for p in points])


def radiation(fields,sites,k,nodes):
    """Vacuum first moment of sampled polarization, direct far-field integral."""
    from cmath import exp
    from math import cos, sin, sqrt
    dipoles = []
    for field,site in zip(fields,sites):
        factor = k*k/(4*pi)*((1.5+.01j)**2-1)*site["material_volume_nm3"]
        dipoles.append((*field["point_nm"],*(factor*complex(*v) for v in field["E"])))
    # Positive Gauss-Legendre nodes and weights on [-1,1].
    rule = {8:[(.1834346424956498,.362683783378362),
               (.525532409916329,.3137066458778873),
               (.7966664774136267,.2223810344533745),
               (.9602898564975363,.1012285362903763)],
            12:[(.1252334085114689,.2491470458134028),
                (.3678314989981802,.2334925365383548),
                (.5873179542866175,.2031674267230659),
                (.7699026741943047,.1600783285433462),
                (.9041172563704749,.1069393259953184),
                (.9815606342467192,.0471753363865118)]}[nodes]
    first = 0.
    for mu,w in rule:
        rho = sqrt(1-mu*mu)
        for uz in (-mu,mu):
            for j in range(2*nodes):
                phi = pi*j/nodes
                ux,uy = rho*cos(phi),rho*sin(phi)
                a = b = c = 0j
                for x,y,z,px,py,pz in dipoles:
                    phase = exp(-1j*k*(x*ux+y*uy+z*uz))
                    a += phase*px
                    b += phase*py
                    c += phase*pz
                transverse = abs(a)**2+abs(b)**2+abs(c)**2-abs(a*ux+b*uy+c*uz)**2
                first += w*uz*transverse*pi/nodes
    return first


def parity_change(fields,sites,k):
    """Replace even and odd components of the sampled field independently."""
    from cmath import exp
    lookup = {tuple(site["ijk"]):i for i,site in enumerate(sites)}
    last = max(i[0] for i in lookup)
    diff = [[complex(*u)-complex(*v) for u,v in zip(site["material_field"],field["E"])]
            for site,field in zip(sites,fields)]

    def force(even,odd):
        work = 0.
        trial = []
        for i,(field,site) in enumerate(zip(fields,sites)):
            j = lookup[tuple(last-v for v in site["ijk"])]
            assert max(abs(a+b) for a,b in zip(site["center_nm"],sites[j]["center_nm"]))<1e-7
            values = [complex(*v)+even*(a+b)/2+odd*(a-b)/2
                      for v,a,b in zip(field["E"],diff[i],diff[j])]
            trial.append(dict(point_nm=site["center_nm"],E=[[v.real,v.imag] for v in values]))
            phase = exp(1j*k*site["center_nm"][2])
            current = ((1.5+.01j)**2-1)*values[0]
            work += k*site["material_volume_nm3"]*((phase.conjugate()+1j*phase)*current).imag
        return (work-radiation(trial,sites,k,12))*1e-15/299792458
    return force(1,0),force(0,1),force(1,1)


with session() as run:
    common = dict(wavelength_nm=532.,force_irradiance_W_m2=1000.)
    ref = run([dict(common,task="mie",radius_nm=80.,n=[1.5,.01])])[0]["result"]
    pressure = ref["momentum"]["longitudinal_N"]
    assert abs(pressure/1.14052136433e-20-1)<1e-9
    for basis in ("constant","incident"):
        for count in (2,3,4):
            case = dict(common,**mesh(count,basis))
            out = run([case])[0]["result"]
            assert out["status"]=="computed"
            force = out["momentum"]
            diff = force["longitudinal_N"]/pressure-1
            first = force["scattered_first_nm2"][2]/ref["momentum"]["scattered_first_nm2"]-1
            ext = out["extinction_nm2"]/ref["extinction_nm2"]-1
            print("Sphere momentum",basis,len(case["cells"]),out["diagnostics"]["blocks"],
                  diff,first,ext)
            if count==4:
                assert abs(diff)<.001 and abs(first)>.04
                if basis=="incident":
                    assert out["diagnostics"]["blocks"]==40 and -.047<first<-.046
                else:
                    assert -.144<first<-.142

    # Sphere symmetry forbids net lateral force here. The stair-step
    # model has only threefold symmetry around this direction.
    from math import sqrt
    axis = [v/sqrt(3) for v in (1,-1,1)]
    p = [v/sqrt(2) for v in (1,1,0)]
    s = [v/sqrt(6) for v in (1,-1,-2)]
    def transverse(count,pol):
        case = dict(common,**mesh(count,"incident"),direction=axis,polarization=pol)
        out = run([case])[0]["result"]
        assert out["status"]=="computed"
        lateral = sum(x*y for x,y in zip(out["momentum"]["force_N"],s))/pressure
        print("Body diagonal",count,out["diagnostics"]["blocks"],lateral)
        return lateral
    values = [transverse(n,p) for n in (2,3,4)]
    assert values[0]>values[1]>0>values[2]
    assert abs(values[2]+.001540434)<1e-7
    assert abs(values[2]+transverse(4,s))<1e-10

    # Keep the same fields and compare force sign as size increases.
    beams = dict(common,counter=dict(amplitude=[0.,1.]))
    for radius in (80,150):
        query = dict(beams,task="mie",radius_nm=radius,n=[1.5,.01])
        exact,more = [r["result"]["standing"] for r in run([query,dict(query,max_order=14)])]
        target = exact["longitudinal_N"]
        assert abs(target/more["longitudinal_N"]-1)<1e-8
        assert (target>0)==(radius==80)
        for count in (3,4):
            case = dict(beams,**mesh(count,"constant",radius))
            approx = run([case])[0]["result"]
            assert approx["status"]=="computed"
            actual = approx["momentum"]["longitudinal_N"]
            if radius==80:
                assert abs(actual/target-1)<.03
            elif count==4:
                assert actual>0>target
            print("Standing sphere",radius,count,target,actual,
                  approx["absorption_nm2"]/exact["absorption_nm2"]-1)

    # Separate constant outer cube refinement from alternative mixtures
    # at the same 4^3 cell locations. All have the sphere's material volume.
    def check_grid(tag,n,pitch,cells,fold=False):
        result = run([dict(beams,task="cubewave",pitch_nm=pitch,cells=cells,
                           origin_nm=[-(n-1)*pitch/2]*3,nodes=6,mirror_xy=fold)])[0]["result"]
        assert result["status"]=="computed"
        if fold:
            assert result["diagnostics"]["independent_cells"]*4==len(cells)
        force = result["momentum"]
        plus,minus = force["extinction_by_wave_nm2"]
        j = force["scattered_first_nm2"][2]
        predicted = (plus-minus-j)*1e-15/299792458
        assert abs(predicted-force["force_N"][2])<1e-30
        print("Shape control",tag,len(cells),plus-minus,j,predicted,result["absorption_nm2"])
        return predicted

    volume = 4*pi*150**3/3
    fixed = []
    for n in (2,3,4):
        cells = [dict(ijk=list(p),n=[1.5,.01]) for p in product(range(n),repeat=3)]
        fixed.append(check_grid("fixed cube",n,volume**(1/3)/n,cells))
    assert -1.64e-19<fixed[-1]<fixed[1]<fixed[0]<-1.22e-19

    grid = run([dict(task="shellgrid",geometry_only=True,radius_nm=150.,
                     core_radius_nm=75.,diameter_cells=4)])[0]["result"]
    assert grid["status"]=="geometry_only" and len(grid["cells"])==64
    pitch = grid["geometry"]["pitch_nm"]
    assert abs(sum(1-c["background_fraction"] for c in grid["cells"])*pitch**3/volume-1)<1e-10
    from cmath import sqrt as root
    chi = complex(1.5,.01)**2-1
    values = []
    for mixing in ("linear","dipole"):
        cells = []
        for c in grid["cells"]:
            f = 1-c["background_fraction"]
            eps = 1+(f*chi if mixing=="linear" else 3*f*chi/(3+(1-f)*chi))
            index = root(eps)
            cells.append(dict(ijk=c["ijk"],n=[index.real,index.imag]))
        values.append(check_grid(mixing,4,pitch,cells))
    assert values[0]<-4e-20 and -3e-21<values[1]<0

    # Integrating the outward normal on a hemisphere gives its projected disk.
    from math import hypot
    for i in range(3):
        for sign in (-1,1):
            area = sum(c["outer_vector_area_nm2"][i] for c in grid["cells"]
                       if (c["ijk"][i]-1.5)*sign>0)
            assert abs(area/(pi*150**2)-sign)<1e-11

    for mode,n in (("radial",4),("surface",4),("surface",6)):
        if n==6:
            grid = run([dict(task="shellgrid",geometry_only=True,radius_nm=150.,
                             core_radius_nm=75.,diameter_cells=n)])[0]["result"]
            pitch = grid["geometry"]["pitch_nm"]
            assert len(grid["cells"])==184
        cells = []
        for c in grid["cells"]:
            f = 1-c["background_fraction"]
            if f>1-1e-10:
                cells.append(dict(ijk=c["ijk"],n=[1.5,.01]))
                continue
            vec = ([i-1.5 for i in c["ijk"]] if mode=="radial"
                   else c["outer_vector_area_nm2"])
            x,y,z = (v/hypot(*vec) for v in vec)
            h = hypot(x,y)  # even mesh, no polar centers
            axes = [[-y/h,x/h,0],[-z*x/h,-z*y/h,h],[x,y,z]]
            t = root(1+f*chi)
            normal = root(1/(1-f+f/(1+chi)))
            indices = [[v.real,v.imag] for v in (t,t,normal)]
            cells.append(dict(ijk=c["ijk"],principal=dict(
                source="synthetic planar mixture "+mode,wavelength_nm=532,
                axes=axes,indices=indices)))
        values.append(check_grid(mode,n,pitch,cells,True))
    assert -4.18e-20<values[3]<-4.16e-20 and -4.11e-20<values[2]<-4.10e-20

    assert -4.96e-20<values[4]<-4.94e-20

    # Counter amplitude i. At vanishing real susceptibility the signed
    # force divided by 2 k V chi I/c is the mean of cos(2 k z).
    from math import cos, sin
    radius = 195.
    k = 2*pi/532
    u = 2*k*radius
    sphere = 3*(sin(u)-u*cos(u))/u**3
    approx = mesh(4,"constant",radius)
    pitch = approx["pitch_nm"]
    centers = [approx["origin_nm"][2]+p["ijk"][2]*pitch for p in approx["cells"]]
    mean = sum(cos(2*k*z) for z in centers)/len(centers)
    t = k*pitch
    stepped = mean*sin(t)/t
    projected = mean*(sin(t/2)/(t/2))**2
    assert sphere<0<stepped<projected
    print("Born geometry",sphere,stepped,projected)
    for chi in (.001,.00001):
        index = sqrt(1+chi)
        scale = 2*k*(4*pi/3)*radius**3*chi*1e-15/299792458
        exact = dict(beams,task="mie",radius_nm=radius,n=index)
        cells = [dict(p,n=index) for p in approx["cells"]]
        grid = dict(beams,**dict(approx,cells=cells))
        left,right = [r["result"] for r in run([exact,grid])]
        assert right["status"]=="computed"
        values = left["standing"]["longitudinal_N"]/scale,right["momentum"]["longitudinal_N"]/scale
        error = max(abs(values[0]-sphere),abs(values[1]-projected))
        assert error<.3*chi
        print("Born check",chi,*values,error)


    # Compare with second-moment shifted dipoles and constant-density row correction.
    # Use the sphere geometry independently of the stepped cube model.
    exact = run([dict(beams,task="mie",radius_nm=150,n=[1.5,.01])])[0]["result"]["standing"]
    target = exact["longitudinal_N"]
    for count in (3,4,5,6):
        sphere = dict(radius_nm=150,n=[1.5,.01],diameter_cells=count)
        out = run([dict(beams,task="voxeliter",pair_cache_bytes=1048576,sphere=sphere)])[0]["result"]
        assert out["status"]=="converged"
        force = out["momentum"]
        actual = force["longitudinal_N"]
        assert actual<0 and abs(actual/target-1)<(.15 if count==3 else .06)
        assert force["recoil_grid_change_N"]<1e-30
        print("Shifted-site force",count,target,actual,actual/target-1,
              out["absorption_nm2"]/exact["absorption_nm2"]-1)

        if count in (4,6):
            other = run([dict(beams,task="voxeliter",pair_cache_bytes=1048576,
                              sphere=dict(sphere,linear_correction=True))])[0]["result"]
            assert other["status"]=="converged"
            def split(m):
                a,b = m["extinction_by_wave_nm2"]
                z = m["scattered_first_nm2"]
                return a-b,z[2] if isinstance(z,list) else z
            e,j = split(exact)
            base,trial = split(force),split(other["momentum"])
            assert abs(trial[0]-e)<abs(base[0]-e) and abs(trial[1]-j)>abs(base[1]-j)
            assert abs(other["absorption_nm2"]-exact["absorption_nm2"])<abs(
                out["absorption_nm2"]-exact["absorption_nm2"])
            print("Linear correction",count,base,trial,(e,j),other["absorption_nm2"],
                  other["momentum"]["longitudinal_N"])

    # Sample the analytic internal field on the same shifted integration
    # sites. Compare volume quadrature alone with the self-consistent solve.
    import cmath
    moments = out["moments"]
    data = dict(beams,task="mie",radius_nm=150,n=[1.5,.01],
                interior_nm=[m["center_nm"] for m in moments])
    calc = run([data])[0]["result"]
    heat = work = 0.
    for field,moment in zip(calc["interior"],moments):
        volume = moment["material_volume_nm3"]
        heat += field["absorption_per_nm"]*volume
        phase = cmath.exp(1j*k*field["point_nm"][2])
        delta = phase-1j*phase.conjugate()
        current = ((1.5+.01j)**2-1)*complex(*field["E"][0])
        work += k*volume*(delta.conjugate()*current).imag
    target_work = split(exact)[0]
    assert abs(heat/exact["absorption_nm2"]-1)<.003
    assert .094<work/target_work-1<.096
    assert abs(work-target_work)>abs(split(out["momentum"])[0]-target_work)
    print("Internal field quadrature",len(moments),heat,work,target_work)


    # Two prescribed unit x sources at k separation 1, relative phase i.
    from math import cos,sin
    unit = 4*pi/(k*k*((1.5+.01j)**2-1))
    fields = [dict(point_nm=[0,0,j/k],E=[[v.real,v.imag],[0,0],[0,0]])
              for j,v in enumerate([unit,1j*unit])]
    angular = radiation(fields,[dict(material_volume_nm3=1.)]*2,k,12)
    assert abs(angular-2*pi*(8*cos(1)-4*sin(1)))<1e-12

    # Equal heat and opposite axial torque for opposite circular states.
    t = 2**-.5
    for sign in (-1,1):
        q = dict(data,incident_xy=[[t,0],[0,sign*t]],absorption_nodes=10)
        del q["interior_nm"]
        result = run([q])[0]["result"]
        heat = result["heating"]
        torque = result["standing"]["axial_torque_N_m"]
        assert abs(heat["absorbed_W"]-exact["absorption_nm2"]*1e-15)<1e-22
        assert abs(sign*torque/3.07687287358e-27-1)<1e-9
        assert all(r["cos2"]==r["sin2"]==0 for r in heat["rings"])
        print("Circular torque",sign,heat["absorbed_W"],torque)
    diagonal = run([dict(q,incident_xy=[[t,0],[t,0]])])[0]["result"]
    assert abs(diagonal["heating"]["cross_xy_nm2"]-362.8)<.001
    assert diagonal["standing"]["axial_torque_N_m"]==0


    # Fixed material volumes. A geometric moment adjustment alone does
    # not certify the sign near a force crossing.
    for radius_nm in (150,142):
        geometry = dict(radius_nm=radius_nm,diameter_cells=6,n=[1.5,.01],
                        match_sixth=True,linear_correction=True)
        result = run([dict(beams,task="voxeliter",pair_cache_bytes=1048576,sphere=geometry)])[0]["result"]
        assert result["status"]=="converged"
        sites = result["moments"]
        calc = run([dict(data,radius_nm=radius_nm,
                         interior_nm=[m["center_nm"] for m in sites])])[0]["result"]
        ref = calc["standing"]
        work = 0.
        for field,moment in zip(calc["interior"],sites):
            phase = cmath.exp(1j*k*field["point_nm"][2])
            delta = phase-1j*phase.conjugate()
            current = ((1.5+.01j)**2-1)*complex(*field["E"][0])
            work += k*moment["material_volume_nm3"]*(delta.conjugate()*current).imag
        predicted = result["momentum"]["longitudinal_N"]
        if radius_nm==150:
            assert abs(work/split(ref)[0]-1)<.01
            assert abs(predicted/ref["longitudinal_N"]-1)<.02
        else:
            assert predicted<0<ref["longitudinal_N"]
        coarse,fine = [radiation(calc["interior"],sites,k,j) for j in (8,12)]
        assert abs(coarse-fine)<.1
        sampled = (work-fine)*1e-15/299792458
        quad = sampled-ref["longitudinal_N"]
        field_change = predicted-sampled
        assert abs(quad+field_change-(predicted-ref["longitudinal_N"]))<1e-32
        even,odd,both = parity_change(calc["interior"],sites,k)
        assert abs(both-predicted)<1e-29
        print("Sphere parity change",radius_nm,even-sampled,odd-sampled,
              both-even-odd+sampled,both)
        print("Sphere source split",radius_nm,coarse,fine,split(ref)[1],
              split(result["momentum"]),sampled,quad,field_change)
        radial = run([dict(beams,task="voxeliter",pair_cache_bytes=1048576,
                           sphere=dict(geometry,radial_correction=True))])[0]["result"]
        assert radial["status"]=="converged"
        updated = radial["momentum"]["longitudinal_N"]
        assert abs(updated-ref["longitudinal_N"])<abs(predicted-ref["longitudinal_N"])
        if radius_nm==142:
            assert 5.5e-22<updated<5.6e-22
        if radius_nm==142:
            trial = run([dict(beams,task="voxeliter",pair_cache_bytes=1048576,sphere=dict(
                         geometry,radial_correction=True,harmonic_correction=True))])[0]["result"]
            assert trial["status"]=="converged"
            diagnostic = trial["momentum"]["longitudinal_N"]
            assert 0<diagnostic<updated<ref["longitudinal_N"]
            print("Trace-free density",radius_nm,diagnostic)
        print("Radial density",radius_nm,updated,split(radial["momentum"]))
        print("Sixth moments",radius_nm,work,split(ref)[0],predicted,ref["longitudinal_N"])


    # Resolve the sign of the reference near the crossing independently
    # of a last-order difference. Retained coefficients are assumed exact.
    q = dict(beams,task="mie",radius_nm=142,n=[1.5,.01],force_tail=True)
    low,mid,high = [r["result"]["standing"] for r in
                    run([dict(q,max_order=l) for l in (4,6,15)])]
    assert low["truncation"]["status"]=="unresolved"
    tail = mid["truncation"]
    assert tail["sign"]=="positive" and tail["force_N"]<9e-25
    assert abs(high["longitudinal_N"]-mid["longitudinal_N"])<=tail["force_N"]
    print("Sphere pressure tail",mid["longitudinal_N"],tail["force_N"],high["longitudinal_N"])


    for half,panels in ((.02,1),(.02,64),(.1,32)):
        box = dict(radius_nm=[142-half,142+half],panels=panels)
        req = dict(q,max_order=7,force_range=box)
        result = run([req])[0]["result"]["standing"]["radius_bound"]
        assert result["status"]=="bounded"
        assert (result["sign"]=="positive")== (panels==64)
        print("Radius interval",box,result["force_N"],result["sign"])
    opposite = run([dict(q,radius_nm=142.1,max_order=15)])[0]["result"]["standing"]
    assert opposite["longitudinal_N"]<0<high["longitudinal_N"]


    for delta in (.00005,.0001):
        box = dict(radius_nm=[141.98,142.02],panels=64,index_radius=delta)
        result = run([dict(q,max_order=7,force_range=box)])[0]["result"]["standing"]["radius_bound"]
        assert (result["sign"]=="positive")== (delta==.00005)
        print("Joint sphere uncertainty",delta,result["force_N"],result["sign"])

    # Preserve independently integrated Cartesian mixed moments even
    # when the force direction is wrong. Larger meshes are opt-in.
    import sys
    for diameter in ((6,7,8) if "--eighth-grid" in sys.argv else (6,)):
        geometry = dict(radius_nm=142,diameter_cells=diameter,n=[1.5,.01],
                        match_eighth=True,linear_correction=True)
        result = run([dict(beams,task="voxeliter",pair_cache_bytes=1048576,sphere=geometry,max_cells=512)])[0]["result"]
        assert result["status"]=="converged"
        sites = result["moments"]
        volume = sum(m["material_volume_nm3"] for m in sites)
        for powers,expected in [((8,0,0),1/33),((6,2,0),1/231),
                                ((4,4,0),1/385),((4,2,2),1/1155)]:
            moment = sum(m["material_volume_nm3"]*
                         (m["center_nm"][0]/142)**powers[0]*
                         (m["center_nm"][1]/142)**powers[1]*
                         (m["center_nm"][2]/142)**powers[2] for m in sites)/volume
            assert abs(moment-expected)<1e-12
        fields = run([dict(data,radius_nm=142,
                           interior_nm=[m["center_nm"] for m in sites])])[0]["result"]
        first = radiation(fields["interior"],sites,k,12)
        work = 0.
        for field,m in zip(fields["interior"],sites):
            phase = cmath.exp(1j*k*field["point_nm"][2])
            delta = phase-1j*phase.conjugate()
            current = ((1.5+.01j)**2-1)*complex(*field["E"][0])
            work += k*m["material_volume_nm3"]*(delta.conjugate()*current).imag
        sampled = (work-first)*1e-15/299792458
        predicted = result["momentum"]["longitudinal_N"]
        assert (predicted>0)==(diameter==8)
        print("Eighth moments",diameter,work,first,sampled,predicted,
              fields["standing"]["longitudinal_N"])

    # Rotate the complete illumination relative to a fixed sphere grid.
    # In the continuum the longitudinal force is invariant and transverse
    # force vanishes. An exact discrete solve need not respect either.
    radius = 142.08
    reference = run([dict(beams,task="mie",radius_nm=radius,n=[1.5,.01],
                          max_order=7,force_tail=True)])[0]["result"]["standing"]
    target = reference["longitudinal_N"]
    assert reference["truncation"]["sign"]=="positive"
    geometry = dict(radius_nm=radius,n=[1.5,.01],diameter_cells=6,match_sixth=True,
                    linear_correction=True,radial_correction=True)
    for axis,pol in [([0,0,1],[1,0,0]),([1,1,1],[1,-1,0])]:
        direction = [v/sum(x*x for x in axis)**.5 for v in axis]
        trial = run([dict(beams,task="voxeliter",sphere=geometry,pair_cache_bytes=1048576,
                          direction=direction,polarization=pol)])[0]["result"]
        assert trial["status"]=="converged"
        momentum = trial["momentum"]
        along = sum(x*y for x,y in zip(direction,momentum["force_N"]))
        lateral = sum((x-along*y)**2 for x,y in zip(momentum["force_N"],direction))**.5
        assert abs(along-momentum["longitudinal_N"])<1e-32
        assert (along>0)==bool(axis[0])
        assert (lateral>1e-23 if axis[0] else lateral<1e-30)
        print("Grid rotation",axis,pol,along,lateral,target,reference["truncation"]["force_N"])

    # Equal volume means of n AND epsilon do not fix the force direction.
    # Independently integrate the material moments by a three-node rule
    # on each half-radius (polynomial degree <=4, weight 3 r^2).
    def means(d):
        total = [0j,0j]
        for center in (.25,.75):
            for node,weight in [(-.6**.5,5/9),(0,8/9),(.6**.5,5/9)]:
                r = center+.25*node
                n = 1.5+.01j+d*(max(0.,2*r-1)-17/32)
                for i in range(2):
                    total[i] += .75*weight*r*r*n**(i+1)
        return total
    assert max(abs(a-b) for a,b in zip(means(.001),means(-.001)))<1e-14
    for d in (-.001,.001):
        n = 1.5-d*17/32
        graded = dict(beams,task="radialsphere",source="synthetic equal volume means",
                      layers=[dict(outer_nm=radius/2,n=[n,.01]),
                              dict(outer_nm=radius,n=[n,.01],outer_n=[n+d,.01])])
        rows = run([dict(graded,max_order=l,steps=m) for l,m in ((9,32),(9,64),(12,64))])
        forces = [item["result"]["standing"]["longitudinal_N"] for item in rows]
        assert all(f*d<0 for f in forces)
        assert abs(forces[1]-forces[0])<1e-26 and abs(forces[2]-forces[1])<1e-28
        final = rows[-1]["result"]
        assert abs(final["volume_minus_optical_nm2"])<2e-5
        print("Equal mean radial pair",d,means(d),forces,final["layer_absorbed_W"])

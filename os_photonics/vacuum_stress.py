"""Finite-surface flux checks for vacuum scatterers. Optional NumPy."""
from math import pi, isfinite
import numpy as np


def _unit(a):
    v = np.asarray(a, dtype=float)
    if v.shape != (3,) or not abs(np.linalg.norm(v)-1) <= 1e-12:
        raise ValueError("expected a real unit triple")
    return v


def _complex(values):
    v = np.asarray(values, dtype=float)
    if v.shape[-1:] != (2,) or not np.isfinite(v).all():
        raise ValueError("expected finite complex pairs")
    return v[...,0]+1j*v[...,1]


def _sphere(terms, k, radius, normals, z, forward=1):
    # Scattered waves only. Use Hankel recurrence, then electromagnetic
    # duality for H: swap electric and magnetic channels and rotate by 90°.
    q = k*radius
    h = [-1j*np.exp(1j*q)/q, -(1+1j/q)*np.exp(1j*q)/q]
    mu = normals[:,2]
    rho = np.sqrt(1-mu*mu)
    c,s = normals[:,0]/rho, normals[:,1]/rho
    et = np.stack([mu*c,mu*s,-rho],axis=1)
    ep = np.stack([-s,c,np.zeros_like(s)],axis=1)
    E = np.zeros_like(normals,dtype=complex)
    H = np.zeros_like(E)
    prev,p = 0.,np.ones_like(mu)
    if not 1 <= len(terms) <= 32:
        raise ValueError("use 1–32 consecutive spherical orders")
    for l,row in enumerate(terms,1):
        if row["l"] != l:
            raise ValueError("missing spherical order")
        pair = _complex([row["a"],row["b"]])
        if pair.shape != (2,):
            raise ValueError("expected two scalar multipole coefficients")
        a,b = pair
        parity = (-1)**(l+1)
        a *= forward+parity*z
        b *= forward-parity*z
        tau = l*mu*p-(l+1)*prev
        w = -1j**(l-1)*(2*l+1)/(l*(l+1))
        radial = w*l*(l+1)*rho*p*h[l]/q
        tangent = w*(h[l-1]-l*h[l]/q)
        azimuth = w*1j*h[l]
        for field,u,v,A,B in ((E,c,-s,a,b),(H,s,c,b,a)):
            field += (u*A*radial)[:,None]*normals
            field += (u*(A*tangent*tau+B*azimuth*p))[:,None]*et
            field += (v*(A*tangent*p+B*azimuth*tau))[:,None]*ep
        prev,p = p, ((2*l+1)*mu*p-(l+1)*prev)/l
        h.append((2*l+1)*h[l]/q-h[l-1])
    return E,H


def _particles(moments,k,points):
    r = np.asarray([m["center_nm"] for m in moments],dtype=float)
    p = _complex([m["moment_nm3"] for m in moments])
    if r.shape != p.shape or r.shape != (len(moments),3):
        raise ValueError("expected electric dipole triples")
    if not np.all(np.linalg.norm(r,axis=1)<np.linalg.norm(points[0])):
        raise ValueError("stress sphere must enclose every dipole")
    E,H = (np.zeros_like(points,dtype=complex) for _ in range(2))
    for i in range(0,len(points),64):
        u = points[i:i+64,None,:]-r
        d = np.linalg.norm(u,axis=2,keepdims=True)
        u /= d
        q = k*d
        phase = np.exp(1j*q)/d**3
        parallel = u*np.sum(p*u,axis=2,keepdims=True)
        E[i:i+64] = np.sum(phase*((q*q+1j*q-1)*p+(3-3j*q-q*q)*parallel),axis=1)
        H[i:i+64] = np.sum(phase*(q*q+1j*q)*np.cross(u,p),axis=1)
    return E,H


def integrate(*,source,wavelength_nm,irradiance_W_m2,surface_nm,object_nm,counter,
              nodes,terms=None,moments=None,direction=(0,0,1),polarization=(1,0,0),jones=((1,0),(0,0)),
              counter_jones=None):
    """Return vector force and net absorption on a sphere centered at the origin."""
    if (not isinstance(source,str) or not source.strip() or (terms is None)==(moments is None)
            or not all(isfinite(x) and x>0 for x in
                       (wavelength_nm,irradiance_W_m2,surface_nm,object_nm))
            or surface_nm<=object_nm or type(nodes) is not int or not 2<=nodes<=128):
        raise ValueError("expected one source representation and an enclosing surface")
    axis,pol = _unit(direction),_unit(polarization)
    amplitudes = _complex(jones)
    if amplitudes.shape != (2,) or abs(np.linalg.norm(amplitudes)-1)>1e-12:
        raise ValueError("expected a normalized transverse Jones pair")
    X,Y = amplitudes/np.linalg.norm(amplitudes)
    if counter_jones is None:
        U,V = X,Y
    else:
        reverse = _complex(counter_jones)
        if reverse.shape != (2,) or abs(np.linalg.norm(reverse)-1)>1e-12:
            raise ValueError("expected a normalized reverse Jones pair in the same lab frame")
        U,V = reverse/np.linalg.norm(reverse)
    transverse = np.cross(axis,pol)
    z = _complex(counter)
    if z.ndim or abs(axis@pol)>1e-12:
        raise ValueError("expected transverse polarization and a complex counter amplitude")
    k = 2*pi/wavelength_nm
    mu,w = np.polynomial.legendre.leggauss(nodes)
    phi = np.arange(2*nodes)*pi/nodes
    rho = np.sqrt(1-mu*mu)[:,None]
    normal = np.stack([rho*np.cos(phi),rho*np.sin(phi),
                       np.broadcast_to(mu[:,None],(nodes,2*nodes))],axis=2).reshape(-1,3)
    area = np.repeat(w,2*nodes)*pi/nodes*surface_nm**2
    points = surface_nm*normal
    if terms is not None:
        frame = np.stack([pol,transverse,axis])
        # Integrate in the beam frame, avoiding coordinate poles.
        def component(normals, fwd, rev):
            if counter_jones is None:
                # Keep the original common-state operation order.
                e,h = _sphere(terms,k,surface_nm,normals,z)
                return fwd*e,fwd*h
            return _sphere(terms,k,surface_nm,normals,z*rev,fwd)

        E,H = component(normal,X,U)
        if Y or V:
            rotation = np.array([[0,1,0],[-1,0,0],[0,0,1]])
            Ey,Hy = component(normal@rotation.T,Y,V)
            E += Ey@rotation
            H += Hy@rotation
        E,H,normal,points = E@frame,H@frame,normal@frame,points@frame
    else:
        E,H = _particles(moments,k,points)
    wave = np.exp(1j*k*(points@axis))[:,None]
    forward = X*pol+Y*transverse
    reverse = U*pol+V*transverse
    if counter_jones is None:
        e = (wave+z*wave.conj())*forward
        h = (wave-z*wave.conj())*np.cross(axis,forward)
    else:
        e = wave*forward+z*wave.conj()*reverse
        h = wave*np.cross(axis,forward)-z*wave.conj()*np.cross(axis,reverse)

    def flux_difference():
        traction = np.zeros_like(normal)
        for field,incident in ((E,e),(H,h)):
            radial = np.sum(field.conj()*normal,axis=1,keepdims=True)
            cross = np.sum(incident.conj()*normal,axis=1,keepdims=True)
            traction += ((field+incident)*radial+field*cross).real
            traction -= normal*np.sum((field*(field/2+incident).conj()).real,axis=1,keepdims=True)
        poynting = np.cross(E,(H+h).conj())+np.cross(e,H.conj())
        outward = np.sum(normal*poynting.real,axis=1)
        return np.column_stack((traction,outward,np.cross(points,traction)))

    total = area@flux_difference()
    if not np.isfinite(total).all():
        raise ArithmeticError("nonfinite stress integral")
    force = total[:3]*irradiance_W_m2*1e-18/299792458
    torque = total[4:]*irradiance_W_m2*1e-27/299792458
    return dict(source=source,surface_nm=surface_nm,nodes=nodes,force_N=force.tolist(),
                torque_Nm=torque.tolist(),
                absorption_nm2=float(-total[3]),longitudinal_N=float(force@axis))


def azimuthal_recoil(*, moments, wavelength_nm, irradiance_W_m2, spin,
                     direction, nodes, azimuths):
    """Outgoing integer angular momentum channels for a common circular drive.

    Requires a centered beam axis through the origin, same lab spin ±1 for
    both waves. Returns the axial torque in excess of spin times heat / omega.
    """
    if (type(spin) is not int or spin not in (-1,1) or type(nodes) is not int
            or not 2 <= nodes <= 128 or type(azimuths) is not int
            or not 3 <= azimuths <= 513 or azimuths%2 == 0
            or not all(isfinite(x) and x>0 for x in (wavelength_nm,irradiance_W_m2))):
        raise ValueError("use unit spin, positive illumination and odd azimuth count")
    z = _unit(direction)
    x = np.cross(np.eye(3)[np.argmin(abs(z))],z)
    x /= np.linalg.norm(x)
    frame = np.stack([x,np.cross(z,x),z])
    r = np.asarray([s["center_nm"] for s in moments],dtype=float)@frame.T
    p = _complex([s["moment_nm3"] for s in moments])@frame.T
    if not len(r) or r.shape != p.shape or r.shape != (len(moments),3):
        raise ValueError("expected electric dipole triples")
    k = 2*pi/wavelength_nm
    m = np.arange(-(azimuths//2),azimuths//2+1)
    phi = np.arange(azimuths)*2*pi/azimuths
    c,s = np.cos(phi),np.sin(phi)
    az = np.stack([-s,c,np.zeros_like(c)],axis=1)
    area = np.zeros(len(m))
    for mu,w in zip(*np.polynomial.legendre.leggauss(nodes)):
        rho = np.sqrt(1-mu*mu)
        polar = np.stack([mu*c,mu*s,np.full_like(c,-rho)],axis=1)
        ray = np.stack([rho*c,rho*s,np.full_like(c,mu)],axis=1)
        far = np.exp(-1j*k*(ray@r.T))@(k*k*p)
        # Local tangent components rotate with the observation direction.
        # Their Fourier index includes both spin and orbital contributions.
        for basis in (az,polar):
            v = np.sum(basis*far,axis=1)
            amp = np.fft.fftshift(np.fft.fft(v))/azimuths
            area += 2*pi*w*abs(amp)**2
    if not np.isfinite(area).all():
        raise ArithmeticError("nonfinite angular power")
    scale = irradiance_W_m2*1e-27/(k*299792458)
    return dict(m=m.tolist(),scattering_nm2=area.tolist(),
                excess_torque_Nm=float((spin-m)@area*scale))

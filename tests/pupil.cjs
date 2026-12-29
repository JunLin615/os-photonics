'use strict';
const pupil=require('../os_photonics/pupil.cjs');
const film=require('../os_photonics/film.cjs');
const waves=require('../os_photonics/waves.cjs');
const Z0=376.730313;
const zero=[0,0], one=[1,0];
const base={wavelength_nm:600,dx_nm:250,dy_nm:300,substrate_n:1.5,
            ex:[[one]],ey:[[zero]]};
function near(a,b,tol=2e-11) {
  if (Array.isArray(b)) {
    if (a.length!==b.length) throw Error('shape mismatch');
    b.forEach((v,i)=>near(a[i],v,tol));
  } else if (!Number.isFinite(a) || Math.abs(a-b)>tol) throw Error('expected '+b+', got '+a);
}
function plane(h,w,u,v,[a,b],bias=0) {
  return Array.from({length:h},(_,j)=>Array.from({length:w},(_,i)=>{
    const t=2*Math.PI*(i*u/w+j*v/h);
    return [a*Math.cos(t)-b*Math.sin(t)+bias,a*Math.sin(t)+b*Math.cos(t)];
  }));
}

const normal=pupil(base);
near(normal.reflected.ex,[[[-0.2,0]]]);
near(normal.transmitted.ex,[[[0.8,0]]]);
near([normal.R,normal.T],[0.04,0.96]);
near(normal.input_power_w/(250*300*1e-18/(2*Z0)),1);

// kx/k0 = 0.36, ky/k0 = 0.48. Tangential p=1, s=i. Independent
// Fresnel admittances are (1.25,1.5) for p and (0.8,1.2) for s.
const angled={...base,dx_nm:600/(5*0.36),dy_nm:600/(4*0.48),substrate_n:Math.sqrt(1.8),
  ex:plane(4,5,1,1,[0.6,-0.8]),ey:plane(4,5,1,1,[0.8,0.6])};
const oblique=pupil(angled);
near(oblique.reflected.ex,plane(4,5,1,1,[-0.6/11,0.16]));
near(oblique.reflected.ez,plane(4,5,1,1,[-0.75/11,0]));
near(oblique.transmitted.ey,plane(4,5,1,1,[8/11,0.48]));
near(oblique.transmitted.ez,plane(4,5,1,1,[-5/11,0]));
near(oblique.R,(1.25/121+0.8/25)/2.05);
near(oblique.balance_error,0);

// Matched uniform layer transports the field by a pure propagation phase.
const free=waves({...angled,z_nm:93});
const slab=pupil({...angled,substrate_n:1,layers:[{n:1,thickness_nm:93}]});
for (const key of ['ex','ey','ez']) near(slab.transmitted[key],free[key]);

// One mixed spectrum in an absorbing stack. Compare averaged normal
// power to separately evaluated scalar film responses, keeping phases.
const stack={...base,substrate_n:[1.5,0.01],layers:[{n:[2,0.3],thickness_nm:110}],
             dx_nm:200,ex:plane(1,5,-1,0,one,1),ey:plane(1,5,0,0,zero)};
const mixed=pupil(stack);
const a=film({...stack,polarization:'p'}), b=film({...stack,polarization:'p',
  angle_deg:Math.asin(0.6)*180/Math.PI});
for (const key of ['R','T','A']) near(mixed[key],(a[key]+1.25*b[key])/2.25);
near(mixed.layer_A,[mixed.A]);
near(mixed.transmitted.ex[0][0],[a.t[0]+b.t[0],a.t[1]+b.t[1]]);
near(mixed.balance_error,0);

// Under total reflection q_exit = 0.75i. Check the evanescent longitudinal field.
const tir=pupil({...base,incident_n:1.5,substrate_n:1,dx_nm:120,
                 ex:plane(1,4,1,0,one),ey:plane(1,4,0,0,zero)});
near([tir.R,tir.T],[1,0]);
const [x,y]=tir.transmitted.ex[0][0];
near(tir.transmitted.ez[0][0],[-5*y/3,5*x/3]);

for (const invalid of [{...stack,dx_nm:100},{angle_deg:30},{ex:[[zero]]},{ey:[[]]}]) {
  let threw=false;
  try { pupil({...base,...invalid}); } catch { threw=true; }
  if (!threw) throw Error('accepted invalid input');
}

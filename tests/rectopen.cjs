'use strict';
const rectopen=require('../os_photonics/rectopen.cjs');
const rectpupil=require('../os_photonics/rectpupil.cjs');
function check(ok) { if (!ok) throw Error('unexpected flanged-guide solution'); }
function near(a,b,t=1e-8) { if (!(Math.abs(a-b)<t)) throw Error(a+' vs '+b); }
const input={wavelength_nm:1000,box_nm:[750,400],n_guide:1.2,n_exterior:1,polarization:'Ey'};
const r=rectopen(input);

const f=r.fine;
near(f.radiated_W+f.R,1);
near(f.R,Math.hypot(...f.r)**2);
check(f.radiated_W>0.9 && f.prescribed_W<0.7 && f.r[1]>0.18);
check(r.green.r_error<5e-5 && r.basis.r_error>0.005 && r.quadrature.r_error<1e-8);
check(f.modes.some(m=>m.type==='TM' && m.reflected_W===0 && Math.hypot(...m.r)>0.1));
const shorter=rectopen({...input,tail:6});
check(shorter.green.r_error>2*r.green.r_error);
const swapped=rectopen({...input,polarization:'Ex',box_nm:[400,750]});
near(swapped.fine.R,f.R);
const large=rectopen({...input,box_nm:[1500,800]});
check(large.fine.R>Math.hypot(...large.fine.r)**2+0.0001);
near(large.fine.R+large.fine.radiated_W,1);
check(large.green.r_error<0.0001);

// The prescribed 1 W aperture limit must reproduce the homogeneous
// rectvector trace with rectpupil's independent angular quadrature.
const grid=x=>Array.from({length:12},()=>Array(12).fill([x,0]));
const fixed=rectpupil({wavelength_nm:1000,box_nm:input.box_nm,core_nm:[500,200],
  n_core:1.2,n_clad:1.2,polarization:'Ey',harmonics:2,
  focus:{na:1,focal_length_nm:10000,ex:grid(0),ey:grid(1)}});
near(fixed.fine.radiated_W,f.prescribed_W,0.0002);

// Fundamental-only load via the analytic TE10 field autocorrelation.
// Independent midpoint quadrature on the displacement triangles.
function green(N,w,h,n) {
  let re=0,im=0;
  const a=1/(2*w);
  for (let i=0;i<N;i++) for (let j=0;j<N;j++) {
    const t=(i+0.5)/N,u=(j+0.5)/N;
    for (const [x,y] of [[t,t*u],[t*u,t]]) {
      const r=Math.hypot(w*x,h*y);
      const p=(1-x)*Math.cos(Math.PI*x),s=Math.sin(Math.PI*x)/Math.PI;
      const f=4*w*h*t*(1-y)*(n*n*(p+s)-a*a*(p-s))/(r*N*N);
      re+=f*Math.sin(2*Math.PI*n*r);
      im-=f*Math.cos(2*Math.PI*n*r);
    }
  }
  return [re,im];
}
const a=green(48,0.75,0.4,1),b=green(96,0.75,0.4,1);
for (let i=0;i<2;i++) near((4*b[i]-a[i])/3,r.green.load[i],1e-6);
for (const bad of [{n_guide:0.6},{n_guide:2},{tail:1},{polarization:'x'}]) {
  let failed=false;
  try {rectopen({...input,...bad});} catch {failed=true;}
  check(failed);
}

// Annular sectors, transported pupil Stokes and coherent receiving modes.
{
const grid=x=>Array.from({length:3},()=>Array(12).fill([x,0]));
const receive={na:0.9,inner_na:0.4,azimuth_rad:[0,Math.PI/2],ex:grid(0),ey:grid(1)};
const q=rectopen({...input,receive}).receive_mode;
const rx=p=>rectopen({...input,receive:{...receive,...p}}).receive_mode;
const st=q.collected.stokes_W;
near(q.solid_angle_sr,Math.PI/2*(Math.sqrt(1-0.4**2)-Math.sqrt(1-0.9**2)));
near(q.incident_W,q.solid_angle_sr);
near(q.guided_W,Math.hypot(...q.amplitude_sqrt_W)**2);
near(q.cone_limit,st[0]);
check(st[2]>0.02 && st[3]>0.0003 && Math.hypot(...st.slice(1))<=st[0]);
check(Math.abs(q.delta_eta)<1e-7 && Math.abs(q.basis_delta_eta)>0.0001);
const mirror=rx({azimuth_rad:[-Math.PI/2,0]});
mirror.collected.stokes_W.forEach((s,i)=>near(s,i<2?st[i]:-st[i]));
const best=rectopen({...input,receive:q.matched}).receive_mode;
near(best.incident_W,1);
near(best.guided_W,q.pixel_limit);
near(best.amplitude_sqrt_W[1],0);
const disk=rx({inner_na:0,na:0.4,azimuth_rad:undefined});
const rim=rx({inner_na:0.9,na:1,azimuth_rad:undefined});
near(disk.cone_limit+4*q.cone_limit+rim.cone_limit,f.radiated_W);
const full=rx({inner_na:0,na:1,azimuth_rad:undefined});
near(full.collected.radial_W,f.radial_W);
near(full.collected.azimuthal_W,f.azimuthal_W);
near(full.collected.stokes_W[2],0);
near(full.collected.stokes_W[3],0);
near(full.eta,0.75811,0.00001);

// Independent narrow-cone slope from the analytic average of the
// aperture trace. Only n=0 odd sine modes survive the spatial integral.
const avg=[0,0];
for (const m of f.modes) if (!m.n) {
  const factor=2*Math.SQRT2/(m.m*Math.PI);
  avg[0]+=factor*(m.r[0]+Number(m.m===1));
  avg[1]+=factor*m.r[1];
}
const tiny=rx({inner_na:0,na:0.0001,azimuth_rad:undefined});
const slope=0.75*0.4*Math.hypot(...avg)**2/f.modes[0].admittance[0];
near(tiny.cone_limit/tiny.solid_angle_sr,slope);
near(tiny.eta/tiny.solid_angle_sr,slope);
for (const bad of [{inner_na:0.91},{azimuth_rad:[1,0]}]) {
  let failed=false;
  try {rx(bad);} catch {failed=true;}
  check(failed);
}
}

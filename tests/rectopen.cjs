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

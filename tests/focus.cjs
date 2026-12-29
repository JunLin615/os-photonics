'use strict';
const focus=require('../os_photonics/focus.cjs');
const tau=2*Math.PI, Z0=376.730313;
const base={n:1.5,na:1.2,focal_length_nm:10000,wavelength_nm:500,points_nm:[[0,0,0]]};
const grid=(h,w,f)=>Array.from({length:h},(_,i)=>
  Array.from({length:w},(_,j)=>f(i,j*tau/w)));
const uniform=(h,w)=>({ex:grid(h,w,()=>[1,0]),ey:grid(h,w,()=>[0,0])});
const near=(a,b,tol=1e-11)=>{
  if (!Number.isFinite(a) || Math.abs(a-b)>tol) throw Error('expected '+b+', got '+a);
};
function check(ok) { if (!ok) throw Error('focus assertion failed'); }

// Continuous, uniform x polarization. Integrate sqrt(c)(1+c) over c.
const k=tau*base.n/base.wavelength_nm, c=0.6, f=base.focal_length_nm;
const exact=-k*f/2*(2/3*(1-c**1.5)+2/5*(1-c**2.5));
const power=base.n/(2*Z0)*Math.PI*(f*0.8e-9)**2;
const coarse=focus({...base,...uniform(8,8)});
const fine=focus({...base,...uniform(64,8)});
near(fine.pupil_power_w/power,1);
const center=fine.samples[0];
const error=out=>Math.abs(out.samples[0].e_v_m[0][1]-exact);
check(error(fine)<error(coarse)/50 && error(fine)<5e-5);
near(center.e_v_m[0][0],0);
near(center.e_v_m[1][1],0);
near(center.e_v_m[2][1],0);
near(center.h_a_m[1][1],center.e_v_m[0][1]*base.n/Z0);
near(center.poynting_w_m2[2],center.e_v_m[0][1]**2*base.n/(2*Z0));

// Radial rays have only longitudinal electric field on axis.
const radial=focus({...base,ex:grid(16,12,(_,p)=>[Math.cos(p),0]),
                            ey:grid(16,12,(_,p)=>[Math.sin(p),0])}).samples[0];
near(radial.e_v_m[0][1],0);
near(radial.e_v_m[1][1],0);
check(radial.e_v_m[2][1]<-1);
for (const v of radial.h_a_m.flat()) near(v,0);

// A single illuminated azimuth isolates an oblique wave, s=(−0.6,0,0.8).
const isolated=focus({...base,ex:[[[0,1],[0,0],[0,0],[0,0]]],ey:uniform(1,4).ey,
  points_nm:[[0,0,0],[base.wavelength_nm/(4*base.n*0.6),0,0],[0,0,1e5]]});
const [origin,shifted]=isolated.samples;
const amp=k*f*0.4/4*Math.sqrt(0.8);
near(origin.e_v_m[0][0],0.8*amp);
near(origin.e_v_m[2][0],0.6*amp);
near(shifted.e_v_m[0][1],-0.8*amp);
near(origin.poynting_w_m2[0]/origin.poynting_w_m2[2],-0.75);
check(isolated.diagnostics.phase_sampling_warning);

for (const invalid of [{na:1.51},{ex:[[[0,0]]]},{points_nm:[[0,NaN,0]]}]) {
  let threw=false;
  try { focus({...base,...uniform(2,4),...invalid}); } catch { threw=true; }
  check(threw);
}

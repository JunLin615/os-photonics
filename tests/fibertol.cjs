'use strict';
const fibertol=require('../os_photonics/fibertol.cjs');
const fiberlaunch=require('../os_photonics/fiberlaunch.cjs');
function check(ok) { if (!ok) throw Error('alignment check failed'); }
function near(a,b,t=1e-7) { if (!(Math.abs(a-b)<t)) throw Error(a+' vs '+b); }
const input={wavelength_nm:1550,n_core:1.45,n_clad:1.444,radius_nm:4100,
  waist_nm:5000,offset_nm:[500,0],tilt_xy:[0.01,0],defocus_nm:10000,relative_loss:0.01};
const r=fibertol(input);

check(r.status==='solved');
near(r.aligned_fraction,r.mode.aligned_fraction);
near(r.diagnostics.beam_window_power,1);
near(r.diagnostics.receiver_window_power,1);
check(r.diagnostics.tail_amplitude_bound<1e-20);
for (const item of Object.values(r.tolerances)) near(item.direct_relative_loss,0.01,0.0002);

// Matched Gaussian receiver: exact offset, tilt and axial defocus limits.
const gaussian={wavelength_nm:1550,waist_nm:5000,receiver:'gaussian',receiver_waist_nm:5000};
const w=gaussian.waist_nm,k=2*Math.PI/1550,zr=k*w*w/2;
const matched=fibertol(gaussian);
near(matched.power_fraction,1);
near(matched.tolerances.offset_nm.coefficient*w*w,1);
near(matched.tolerances.tilt_xy.coefficient/(k*w)**2,0.25);
near(matched.tolerances.defocus_nm.coefficient*zr*zr,0.25);
const u=fibertol({...gaussian,offset_nm:[1000,0],tilt_xy:[0.02,0]});
near(u.power_fraction,Math.exp(-0.04-(k*w*0.02/2)**2));
near(Math.atan2(u.amplitude[1],u.amplitude[0]),k*1000*0.02/2);
const t=fibertol({...gaussian,defocus_nm:zr});
near(t.amplitude[0],0.8);
near(t.amplitude[1],-0.4);
near(t.power_fraction,0.8);

// Independently sample the propagated envelope on a Cartesian plane,
// using fiberlaunch to shift the receiving fiber and impose the tilt.
const axis=Array.from({length:129},(_,i)=>(i-64)*0.25e-6);
const z=input.defocus_nm, a=z/zr, slope=input.tilt_xy[0];
const field_per_m=axis.map(y=>axis.map(x=>{
  const rho=((x*1e9)**2+(y*1e9)**2)/(w*w*(1+a*a));
  const phase=rho*a+k*(input.offset_nm[0]*slope+z*slope*slope/2);
  const amp=Math.sqrt(2/Math.PI)*1e9/w*Math.exp(-rho)/(1+a*a);
  return [amp*(Math.cos(phase)+a*Math.sin(phase)),amp*(Math.sin(phase)-a*Math.cos(phase))];
}));
const independent=fiberlaunch({...input,phase_reference:'plane',
  offset_m:[-r.beam_center_nm[0]*1e-9,0],
  focal:{frame:'bench',source:'Cartesian synthetic',x_m:axis,y_m:axis,field_per_m}});
near(r.amplitude[0],independent.window_amplitude[0],2e-6);
near(r.amplitude[1],independent.window_amplitude[1],2e-6);
const missed=fibertol({...gaussian,offset_nm:[50000,0],azimuths:16});
check(missed.status==='unresolved' && missed.reason==='quadrature');
for (const bad of [{n:0},{tilt_xy:[0.4,0]},{relative_loss:1},{azimuths:10}]) {
  let failed=false;
  try {fibertol({...input,...bad});} catch {failed=true;}
  check(failed);
}

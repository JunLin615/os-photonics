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

// Misalignment under a fixed angular support. Phase-only replay
// preserves every pixel's Jones vector up to a common phase.
{
const grid=x=>Array.from({length:3},()=>Array(12).fill([x,0]));
const receive={na:0.9,inner_na:0.4,azimuth_rad:[0,Math.PI/2],ex:grid(0),ey:grid(1)};
const launch={...receive,offset_nm:[180,-110,300],rotation_rad:0.4};
const fast={...input,harmonics:2,tail:6};
const v=rectopen({...fast,receive:launch}).receive_mode;
const d=v.alignment;

const run=p=>rectopen({...fast,receive:{...launch,...p}}).receive_mode;
const replay=run(d.phase_only);
near(replay.eta,d.phase_only_eta);
near(replay.incident_W,v.incident_W);
near(replay.amplitude_sqrt_W[1],0);
near(run({rotation_rad:launch.rotation_rad+d.rotation_delta_rad}).eta,d.rotation_eta);
near(run(v.matched).guided_W,v.pixel_limit);
check(v.eta<d.phase_only_eta && v.eta<d.rotation_eta && d.phase_only_eta<v.pixel_limit);
check(!d.phase_sampling_warning && Math.abs(d.delta_phase_only_eta)<1e-6);
for (let i=0;i<3;i++) {
  const shift=h=>run({offset_nm:launch.offset_nm.map((x,j)=>i===j?x+h:x)});
  const a=shift(-0.5),b=shift(0.5);
  near(b.eta-a.eta,d.eta_gradient_per_nm[i],1e-9);
  for (let j=0;j<2;j++) near(b.amplitude_sqrt_W[j]-a.amplitude_sqrt_W[j],
    d.amplitude_gradient_per_nm[i][j],1e-8);
}

// A uniform full disk has a null crossed polarization by symmetry.
// In a narrow cone the axial offset reduces to a common phase.
const disk={na:0.8,inner_na:0,azimuth_rad:undefined,offset_nm:[0,0,0],rotation_rad:0};
const co=run(disk);
const tilted=run({...disk,rotation_rad:0.52});
near(tilted.eta,co.eta*Math.cos(0.52)**2);
near(tilted.alignment.rotation_delta_rad,-0.52);
near(tilted.alignment.rotation_eta,co.eta);
const circular=run({...disk,ex:grid(1),ey:grid(0).map(row=>row.map(()=>[0,1]))});
check(circular.alignment.rotation_delta_rad===null);
check(run({...disk,offset_nm:[3000,0,0]}).alignment.phase_sampling_warning);
const small=run({...disk,na:1e-4}),delayed=run({...disk,na:1e-4,offset_nm:[0,0,250]});
near(delayed.amplitude_sqrt_W[0],-small.amplitude_sqrt_W[1],1e-11);
near(delayed.amplitude_sqrt_W[1],small.amplitude_sqrt_W[0],1e-11);
for (const bad of [{offset_nm:[1,2]},{rotation_rad:null}]) {
  let failed=false;
  try {run(bad);} catch {failed=true;}
  check(failed);
}
}

// Connect the centered dielectric lead to the actual flanged aperture.
{
const grid=x=>Array.from({length:3},()=>Array(12).fill([x,0]));
const input={wavelength_nm:1000,box_nm:[750,400],n_exterior:1,polarization:'Ey',
  guide:{core_nm:[450,200],n_core:1.8,n_clad:1.2},
  receive:{na:0.9,uncertainty:{phase_rad:0.05,rotation_rad:0.1},ex:grid(0),ey:grid(1)}};
const r=rectopen(input);
const f=r.fine,q=r.receive_mode;
check(f.lead.above_cladding && f.lead.rectfacet_sign===-1);
near(f.radiated_W+f.R,1);
check(r.green.r_error<0.0002 && Math.abs(f.radiated_W-f.prescribed_W)>0.3);
check(q.eta>0.6 && q.eta<0.63);
const {guide,...plain}=input;
const bulk=rectopen({...plain,n_guide:1.2});
const homogeneous=rectopen({...input,guide:{...guide,n_core:1.2}});
for (let j=0;j<2;j++) {
  near(homogeneous.fine.r[j],bulk.fine.r[j]);
  near(homogeneous.receive_mode.amplitude_sqrt_W[j],bulk.receive_mode.amplitude_sqrt_W[j]);
}
const reverse=rectopen({...input,box_nm:[400,750],polarization:'Ex',
  guide:{...guide,core_nm:[200,450]},receive:{na:0.9,ex:grid(1),ey:grid(0)}});
near(reverse.fine.R,f.R);
near(reverse.receive_mode.eta,q.eta);
check(reverse.fine.lead.rectfacet_sign===1);
const best=rectopen({...input,receive:q.matched}).receive_mode;
near(best.guided_W,q.pixel_limit);
near(best.amplitude_sqrt_W[1],0);

// Independent per-pixel phase and polarization errors on the given y launch.
function disturbed(x) {
  return grid(0).map((row,i)=>row.map((_,j)=>{
    const p=((i+j)%2?1:-1)*0.05,theta=(j%3?1:-1)*0.1;
    const a=x?-Math.sin(theta):Math.cos(theta);
    return [a*Math.cos(p),a*Math.sin(p)];
  }));
}
const perturbed=rectopen({...input,receive:{na:0.9,ex:disturbed(true),ey:disturbed(false)}}).receive_mode;
const s=q.sensitivity;
near(perturbed.incident_W,q.incident_W);
check(perturbed.eta>=s.eta_interval[0] && perturbed.eta<=s.eta_interval[1]);
const phase=v=>Math.atan2(v.amplitude_sqrt_W[1],v.amplitude_sqrt_W[0]);
check(Math.abs(phase(perturbed)-phase(q))<=s.phase_error_rad);
const dark=rectopen({...input,receive:{...input.receive,ex:grid(1),ey:grid(0)}}).receive_mode;
near(dark.eta,0);
check(dark.sensitivity.phase_error_rad===null);
for(const bad of [{n_guide:1.2},{guide:{...guide,core_nm:[750,300]}},
  {receive:{...input.receive,uncertainty:{phase_rad:-1,rotation_rad:0}}}]) {
  let failed=false;
  try {rectopen({...input,...bad});} catch {failed=true;}
  check(failed);
}
}

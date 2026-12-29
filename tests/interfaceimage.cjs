"use strict";
const run=require("../os_photonics/interfaceimage.cjs");
const sample={"task":"interfaceimage","source":"synthetic","body":{"semiaxes_nm":[12,8,6],"n":[1.55,0.02],"wavelength_nm":800,"substrate_n":1.5,"height_nm":40,"angle_deg":30,"polarization":"p"},"na":1.4,"magnification":20,"irradiance_W_m2":1000000,"x_m":[-0.000001,0,0.000001],"y_m":[-0.000001,0,0.000001]};
function near(a,b,tol=1e-12) { if (!(Math.abs(a-b)<=tol)) throw Error(a+" vs "+b) }
function check(x) { if (!x) throw Error("interfaceimage check failed") }
const calc=change=>run({...sample,...change});
const full=calc({na:1.5}),low=calc({na:1}),annular=calc({inner_na:1}),base=calc({});
near(full.collected_nm2,full.optical.lower_nm2);
near(full.supercritical_nm2,full.optical.supercritical_nm2);
near(low.collected_nm2,full.optical.lower_propagating_nm2);
near(annular.ordinary_nm2,0);
near(base.collected_nm2,low.collected_nm2+annular.collected_nm2);
for (let i=0;i<2;i++) for (let j=0;j<2;j++) for (let l=0;l<2;l++) {
  const field=r=>r.field_sqrt_W_per_m[2][i][j][l];
  near(field(base),field(low)+field(annular));
}

// Independent on-axis Fourier integral using the downward incident
// angular spectrum and forward Fresnel transmission, in host coordinates.
// Analytic azimuth integration leaves only the transverse p_x source.
const mul=([a,b],[c,d])=>[a*c-b*d,b*c+a*d];
const div=(a,[x,y])=>mul(a,[x/(x*x+y*y),-y/(x*x+y*y)]);
const pi=Math.PI,k=2*pi/800,m=1.5,kh=k*40;
const px=base.optical.moment_nm3[0],N=10000,amp=[0,0];
for (const evanescent of [false,true]) {
  const step=(evanescent?Math.sqrt(1.4**2-1):1)/N;
  for (let j=0;j<N;j++) {
    const t=(j+.5)*step,w=evanescent?[0,t]:[t,0];
    const v=Math.sqrt(m*m-1+(evanescent?-t*t:t*t));
    const ts=div(mul([2,0],w),[w[0]+v,w[1]]);
    const tp=div(mul([2*m,0],w),[m*m*w[0]+v,m*m*w[1]]);
    const radial=mul(w,tp);
    const sum=[ts[0]+radial[0],ts[1]+radial[1]];
    const propagation=evanescent?[0,-Math.exp(-kh*t)]:[Math.cos(kh*t),Math.sin(kh*t)];
    const term=mul(px,mul(propagation,sum));
    for (const l of [0,1]) amp[l]+=term[l]*step*k**3*Math.sqrt(v)*1e3/(2*20);
  }
}
for (const l of [0,1]) {
  near(amp[l],base.field_sqrt_W_per_m[1][1][0][l],1e-10);
  near(base.field_sqrt_W_per_m[1][1][1][l],0);
}
const r=Math.SQRT1_2;
const plus=calc({analyzer:[[r,0],[0,-r]]});
const minus=calc({analyzer:[[r,0],[0,r]]});
near(plus.selected_W+minus.selected_W,base.collected_W,1e-25);
near(plus.irradiance_W_m2[2][2]-minus.irradiance_W_m2[2][2],base.stokes_W_m2[2][2][3]);
check(base.stokes_W_m2[2][2][3]>0);
const matched=calc({body:{...sample.body,substrate_n:1},na:.8});
// Use the actual dipole weights for an anisotropic body.
const [x,,z]=matched.optical.moment_nm3;
const X=Math.hypot(...x)**2,Z=Math.hypot(...z)**2;
near(matched.collected_nm2/matched.optical.scattering_nm2,
  ((4-3*.6-.6**3)/8*X+(2-3*.6+.6**3)/4*Z)/(X+Z));
const detector={shape:[1,1],center_m:[0,0],pitch_m:[2e-6,2e-6]};
const pixel=calc({detector});
const w=[.5,1,.5];
let flux=0;
base.irradiance_W_m2.forEach((row,j)=>row.forEach((v,i)=>{flux+=v*w[i]*w[j]*1e-12}));
near(pixel.detector.active_W,flux,1e-26);
const dark=calc({body:{...sample.body,n:1},detector});
check(dark.status==="dark"&&dark.detector.active_W===0);
const unresolved=calc({body:{...sample.body,height_nm:3600,panels:1}});
check(unresolved.status==="source_unresolved");
let bad=false;
try {calc({inner_na:1.4})} catch {bad=true}
check(bad);

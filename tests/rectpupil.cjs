'use strict';
const rectpupil=require('../os_photonics/rectpupil.cjs');
const rectvector=require('../os_photonics/rectvector.cjs');
const focus=require('../os_photonics/focus.cjs');
function check(ok) { if (!ok) throw Error('unexpected aperture result'); }
function near(a,b,t=1e-8) { if (!(Math.abs(a-b)<t)) throw Error(a+' vs '+b); }
const grid=x=>Array.from({length:3},()=>Array(12).fill([x,0]));
const input={wavelength_nm:1000,box_nm:[1750,1250],core_nm:[750,250],n_core:2,
  n_clad:1.45,polarization:'Ex',harmonics:3,
  focus:{na:0.9,focal_length_nm:10000,ex:grid(1),ey:grid(0)}};
const r=rectpupil(input);

check(r.fine.eta>0.8 && r.fine.eta<r.fine.pixel_limit && r.fine.pixel_limit<r.fine.collection_limit);
check(r.fine.radial_W>0 && r.fine.azimuthal_W>0 && r.fine.radiated_W<0.6);
near(r.fine.radial_W+r.fine.azimuthal_W,r.fine.collected_W);
const optimum=rectpupil({...input,focus:r.fine.matched_focus});
near(optimum.fine.pupil_W,1);
near(optimum.fine.overlap[0],Math.sqrt(r.fine.pixel_limit));
near(optimum.fine.overlap[1],0);
const cross=rectpupil({...input,focus:{...input.focus,ex:grid(0),ey:grid(1)}});
near(cross.fine.eta,0);
const rotated=rectpupil({...input,polarization:'Ey',box_nm:[1250,1750],core_nm:[250,750],
  focus:{...input.focus,ex:grid(0),ey:grid(1)}});
near(rotated.fine.eta,r.fine.eta);
near(rotated.fine.radiated_W,r.fine.radiated_W);

// Independent spatial calculation of the reciprocal voltage using focus
// and numerical area integration of both tangential field components.
const mode=rectvector.sector({...input,spacing_nm:250,core_cells:[3,1],padding_cells:[2,2]},6,'Ex',0);
const pupil={...input.focus,ey:grid(0).map(row=>row.map((_,j)=>[0,Math.sin(j*Math.PI/3)]))};
const test=rectpupil({...input,focus:pupil}).coarse;
function spatial(step) {
  const points_nm=[];
  for (let y=step/2;y<1250;y+=step)
    for (let x=step/2;x<1750;x+=step) points_nm.push([x-875,y-625,0]);
  const result=focus({...pupil,wavelength_nm:1000,points_nm});
  const sum=[0,0];
  for (const {point_nm:[x,y],h_a_m:h} of result.samples) {
    let X=0,Y=0;
    for (const {m,n,A,B,C} of mode.H_series_A_m) {
      const a=m*Math.PI/1750,d=n*Math.PI/1250;
      const scale=Math.sqrt((m?2:1)*(n?2:1));
      X+=scale*(mode.n_eff*B+d*C*1000/(2*Math.PI))*Math.cos(a*(x+875))*Math.sin(d*(y+625));
      Y-=scale*(mode.n_eff*A+a*C*1000/(2*Math.PI))*Math.sin(a*(x+875))*Math.cos(d*(y+625));
    }
    const index=Math.abs(x)<375 && Math.abs(y)<125?2:1.45;
    for (let j=0;j<2;j++) sum[j]+=(X*h[1][j]-Y*h[0][j])*376.730313668/index**2;
  }
  return sum.map(x=>x*(step*1e-9)**2/2/Math.sqrt(test.radiated_W*result.pupil_power_w));
}
const a=spatial(50),b=spatial(25);
for (let i=0;i<2;i++) near((4*b[i]-a[i])/3,test.overlap[i],0.0001);

// Electrically small aperture in the exterior. The TE01 electric
// transform approaches a constant with a known 4 pi / 3 angular integral.
// Large synthetic internal n keeps the narrow input port above cutoff.
const tiny=rectpupil({...input,box_nm:[15,20],core_nm:[5,10],n_core:50,n_clad:50,
  harmonics:2,focus:{...input.focus,ex:Array(12).fill(grid(1)[0]),ey:Array(12).fill(grid(0)[0])}});
const area=15*20*1e-18,beta=Math.sqrt(50**2-25**2),c=Math.sqrt(1-0.9**2);
const E2=4*376.730313668/(area*beta);
const limit=E2*(area*2/Math.PI)**2*1e12*4*Math.PI/(3*2*376.730313668);
near(tiny.fine.radiated_W/limit,1,0.001);
near(tiny.fine.collection_limit,1-(3*c+c**3)/4,0.001);

for (const bad of [{focus:{...input.focus,ex:grid(0)}},{core_nm:[2000,250]},{harmonics:1}]) {
  let failed=false;
  try {rectpupil({...input,...bad});} catch {failed=true;}
  check(failed);
}

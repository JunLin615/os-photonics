'use strict';
const decompose=require('../os_photonics/zernike.cjs');
const wavefront=require('../os_photonics/wavefront.cjs');
function near(a,b,tol=1e-10) {
  if (Array.isArray(b)) {
    if (a.length!==b.length) throw Error('shape mismatch');
    b.forEach((x,i)=>near(a[i],x,tol));
  } else if (!Number.isFinite(a)||Math.abs(a-b)>tol) throw Error('expected '+b+', got '+a);
}
function check(ok) { if (!ok) throw Error('invalid decomposition'); }
const center_m=[0.002,-0.001,0],radius_m=0.001;
const xy=[[0,0],[0.7,0.3],[-0.8,-0.4],[-0.3,0.4],[0.1,-0.7],[0.2,0.8],
          [-0.2,-0.1],[0.4,0.4],[-0.6,0.1],[0.4,-0.7],[0.5,0.1]];
const points_m=xy.map(([x,y])=>[center_m[0]+radius_m*x,center_m[1]+radius_m*y,0]);
const area_m2=xy.map((_,i)=>(i+1)*1e-8);
const modes=[[0,0],[1,1],[1,-1],[2,0],[2,-2],[3,1],[4,0]];
// Independent Cartesian forms for tilt, defocus, astigmatism, coma and spherical.
const opd_m=xy.map(([x,y])=>{
  const u=x*x+y*y;
  return 1e-9*(1+4*x-6*y+4*Math.sqrt(3)*(2*u-1)+10*Math.sqrt(6)*x*y+
    6*Math.sqrt(8)*x*(3*u-2)+7*Math.sqrt(5)*(6*u*u-6*u+1));
});
const base={frame:'bench',source:'synthetic',points_m,area_m2,opd_m,center_m,radius_m,modes};
const exact=decompose(base);
near(exact.coefficients_m.map(x=>x*1e9),[1,2,-3,4,5,6,7]);
near(exact.residual_rms_m,0,1e-21);
check(exact.rank===7&&exact.condition_inf_R>=1);

// Compare weighted piston and two tilts to the independent plane fit.
const reference=wavefront({...base,wavelength_nm:532,
  displacement_m:opd_m.map(v=>[0,0,v/2])});
const plane=decompose({...base,opd_m:reference.opd_m,modes:modes.slice(0,3)});
near(plane.residual_m,reference.residual_m,1e-21);
near(plane.residual_rms_m,reference.plane_removed.rms_m,1e-21);
near(plane.coefficients_m.slice(1).map(v=>2*v/radius_m),reference.gradient,1e-17);

const holes=decompose({...base,mask:xy.map((_,i)=>i!==1),inner_radius_m:0.0001,
  opd_m:opd_m.map((v,i)=>i===2?null:v)});
near(holes.coverage,60/63);
near(holes.coefficients_m.map(v=>v*1e9),[1,2,-3,4,5,6,7]);
for (const i of [0,1,2]) check(holes.fitted_m[i]===null&&holes.residual_m[i]===null);
check(holes.sample_status.slice(0,3).join(',')==='outside,masked,missing');

const line=decompose({...base,points_m:points_m.map(p=>[p[0],center_m[1],0]),
  modes:modes.slice(0,3)});
check(line.status==='rank_deficient'&&line.rank===2&&line.coefficients_m===null);
const missing=decompose({...base,opd_m:opd_m.map(()=>null)});
check(missing.rank===0&&missing.coverage===0&&missing.residual_rms_m===null);

// Gaussian quadrature in squared radius integrates defocus RMS exactly.
const radii=[-1,1].map(sign=>Math.sqrt((1+sign/Math.sqrt(3))/2));
const disk=decompose({...base,center_m:[0,0,0],points_m:radii.map(r=>[radius_m*r,0,0]),
  area_m2:[1e-6,1e-6],modes:[[0,0]],opd_m:[-1e-9,1e-9]});
near(disk.residual_rms_m,1e-9,1e-22);
for (const invalid of [{modes:[[2,1]]},{modes:[[0,0],[0,0]]},{area_m2:area_m2.map(()=>0)},
                       {radius_m:0},{rank_rtol:1},{mask:[true]}]) {
  let threw=false;
  try { decompose({...base,...invalid}); } catch { threw=true; }
  check(threw);
}

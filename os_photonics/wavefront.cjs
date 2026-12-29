"use strict";

// Uniform-amplitude plane wave, parallel phase-screen approximation.
// Remove the best area-weighted affine OPD, then evaluate coherent sums.
module.exports = function wavefront({source,frame,points_m,displacement_m,area_m2,
                                    wavelength_nm,angle_deg=0,incident_n=1}) {
  function check(ok,msg) {
    if (!ok) throw new RangeError(msg);
  }
  const xyz = v=>Array.isArray(v) && v.length===3 && v.every(Number.isFinite);
  const positive = x=>Number.isFinite(x) && x>0;
  check(typeof source==="string" && source.trim() && frame==="bench","specify bench and source");
  check(positive(wavelength_nm) && Number.isFinite(angle_deg) && Math.abs(angle_deg)<90
    && positive(incident_n),"invalid beam");
  check(Array.isArray(points_m) && points_m.length>=3 && points_m.every(xyz)
    && points_m.every(p=>p[2]===points_m[0][2]), "expected planar bench points");
  const count = points_m.length;
  check(Array.isArray(displacement_m) && displacement_m.length===count && displacement_m.every(xyz)
    && Array.isArray(area_m2) && area_m2.length===count && area_m2.every(positive),
    "one displacement and positive area per point");
  const area = area_m2.reduce((s,a)=>s+a,0);
  const mean = values=>values.reduce((s,v,i)=>s+v*(area_m2[i]/area),0);
  const product = (a,b)=>mean(a.map((v,i)=>v*b[i]));
  const centered = arr=>{
    const avg = mean(arr);
    return arr.map(x=>x-avg);
  };
  const x = centered(points_m.map(p=>p[0])), y = centered(points_m.map(p=>p[1]));
  const factor = 2*incident_n*Math.cos(angle_deg*Math.PI/180);
  const opd_m = displacement_m.map(d=>factor*d[2]);
  const z = centered(opd_m);
  const xx = product(x,x), xy = product(x,y), yy = product(y,y);
  const xz = product(x,z), yz = product(y,z), det = xx*yy-xy*xy;
  check(det>1e-12*(xx+yy)**2,"unresolved pupil span");
  const gx = (yy*xz-xy*yz)/det, gy = (xx*yz-xy*xz)/det;
  const residual_m = z.map((v,i)=>v-gx*x[i]-gy*y[i]);
  function metrics(path) {
    const phase_rad = path.map(v=>2*Math.PI*1e9*v/wavelength_nm);
    const re = mean(phase_rad.map(Math.cos)), im = mean(phase_rad.map(Math.sin));
    return {phase_rad,rms_m:Math.sqrt(product(path,path)),
      pv_m:path.reduce((a,b)=>Math.max(a,b))-path.reduce((a,b)=>Math.min(a,b)),
      relative_axial_intensity:re*re+im*im};
  }
  return {area_m2:area,opd_m,piston_m:mean(opd_m),gradient:[gx,gy],
    residual_m,piston_removed:metrics(z),plane_removed:metrics(residual_m)};
};

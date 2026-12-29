"use strict";
const solve=require("../os_photonics/subvoxel.cjs");
const exact=require("../os_photonics/submie.cjs");
const point=require("../os_photonics/interfacebody.cjs");
const sample={"task":"subvoxel","wavelength_nm":532,"substrate_n":1.5,"sphere":{"center_nm":[0,0,90],"radius_nm":60,"diameter_cells":3,"n":[1.5,0.02]}};
const {sphere,...common}=sample;
function check(x){if(!x) throw Error("subvoxel check failed")}
function near(x,y,t=1e-8){if(!(Math.abs(x-y)<=t)) throw Error(x+" vs "+y)}

// Match volume polarizability, including radiation reaction. The point
// reference uses the incoming phase at the center, our phase is at z=0.
const single={...common,pitch_nm:20,origin_nm:[0,0,32],feedback_rtol:1e-10,
  cells:[{ijk:[0,0,0],n:sphere.n}]};
const R=20*Math.cbrt(3/(4*Math.PI));
const ref=point({...common,semiaxes_nm:[R,R,R],n:sphere.n,height_nm:32,polarization:"p"});
const one=solve(single);
check(one.status==="computed");
for(const key of ["scattering_nm2","upper_nm2","supercritical_nm2","absorption_nm2"])
  near(one[key],ref[key]);
const [x,y]=ref.moment_nm3[0],a=2*Math.PI*32/532;
near(one.moments[0].moment_nm3[0][0],x*Math.cos(a)+y*Math.sin(a));
near(one.moments[0].moment_nm3[0][1],y*Math.cos(a)-x*Math.sin(a));

// Noncoplanar dielectric pair with mixed xz interactions. Rotating the
// sites by 90 degrees along with the incident polarization preserves power.
const pair={...single,cells:[...single.cells,{ijk:[2,1,1],n:1.7}]};
const v=solve(pair),rot=solve({...pair,polarization:"y",
  cells:[...single.cells,{ijk:[-1,2,1],n:1.7}]});
check(v.status==="computed"&&rot.status==="computed");
near(v.balance_error_nm2,0);
near(v.scattering_nm2,rot.scattering_nm2);
near(v.moments[0].moment_nm3[2][0],rot.moments[0].moment_nm3[2][0]);
check(solve({...pair,max_iterations:0}).status==="inner_unresolved");
check(solve({...pair,feedback_steps:0}).status==="feedback_unresolved");
check(solve({...pair,panels:1,quadrature_rtol:1e-9}).status==="quadrature_unresolved");
check(solve({...common,sphere:{...sphere,diameter_cells:5}}).status==="over_budget");

// Five small grids. Keep the center fixed for the equal-volume sensitivity.
const reference=radius_nm=>exact({...common,radius_nm,height_nm:90,n:sphere.n});
const pupil={"inner_na":1.1,"na":1.4,"stokes":[1,1,0,0],"analyzer":[-1,0,0]};
const target=exact({...common,radius_nm:60,height_nm:90,n:sphere.n,collection:pupil});
check(target.collection.status==="computed");
check(target.status==="computed");
function raster(d) {
  const cells=[],pitch_nm=120/d,o=(1-d)*pitch_nm/2;
  for(let x=0;x<d;x++) for(let y=0;y<d;y++) for(let z=0;z<d;z++)
    if(Math.hypot(2*x+1-d,2*y+1-d,2*z+1-d)<=d)
      cells.push({ijk:[x,y,z],n:sphere.n});
  return solve({...common,cells,pitch_nm,origin_nm:[o,o,90+o]});
}
const results=[];
for(const d of [2,3,4]) {
  const r=solve({...sample,collection:pupil,sphere:{...sphere,diameter_cells:d}});
  check(r.status==="computed");
  near(r.absorption_nm2,r.sphere.integrated_absorption_nm2);
  near(r.sphere.occupied_nm3,4*Math.PI*60**3/3);
  const bias=r.scattering_nm2-target.scattering_nm2;
  near(bias,[-6.952746,-2.742901,-1.674075][d-2],1e-5);
  const row={d,bias,absorption_bias:r.absorption_nm2-target.absorption_nm2};
  check(r.collection.status==="computed");
  row.annulus_bias=r.collection.collected_nm2-target.collection.collected_nm2;
  row.crossed_bias=r.collection.selected_nm2-target.collection.selected_nm2;
  near(row.annulus_bias,[-.506950,-.389614,-.264936][d-2],1e-5);
  near(row.crossed_bias,[.435565,.226136,.144285][d-2],1e-5);
  if(d!==2) {
    const grid=raster(d),matched=reference(Math.cbrt(3*grid.diagnostics.volume_nm3/(4*Math.PI)));
    check(grid.status==="computed"&&matched.status==="computed");
    row.volume_shift=matched.scattering_nm2-target.scattering_nm2;
    row.remainder=grid.scattering_nm2-matched.scattering_nm2;
    near(row.remainder,[-15.138289,-1.759538][d-3],1e-5);
  }
  results.push(row);
}
if(require.main===module) console.log(JSON.stringify(results));

// Azimuth asymmetry: rotate both sites, analyzer frame and incident field.
// A lab rotation by 90 degrees negates Q,U but preserves I,V.
const asym={"task":"subvoxel","wavelength_nm":532,"substrate_n":1.5,"pitch_nm":20,"origin_nm":[0,0,80],"cells":[{"ijk":[0,0,0],"n":[1.5,0.02]},{"ijk":[8,2,1],"n":1.7}],"collection":{"inner_na":1.1,"na":1.4,"analyzer":[0,0,1],"span_deg":60,"azimuth_deg":0}};
const sector=(azimuth_deg,span_deg=60,azimuth_nodes=12)=>solve({...asym,azimuth_nodes,
  collection:{...asym.collection,azimuth_deg,span_deg}}).collection;
const first=sector(0),turned=solve({...asym,polarization:"y",
  cells:[single.cells[0],{ijk:[-2,8,1],n:1.7}],
  collection:{...asym.collection,azimuth_deg:90}}).collection;
check(first.status==="computed"&&turned.status==="computed");
first.stokes_nm2.forEach((s,i)=>near(s,[1,-1,-1,1][i]*turned.stokes_nm2[i],1e-12));
near(first.selected_nm2,turned.selected_nm2,1e-12);
check(sector(90).selected_nm2>10*first.selected_nm2);
check(sector(0,360).status==="quadrature_unresolved");
check(sector(0,360,6).status==="source_unresolved");
const ring=sector(0,360,24);
check(ring.status==="computed");
const segments=Array.from({length:6},(_,i)=>sector(60*i));
for(const key of ["s_nm2","p_nm2","collected_nm2","selected_nm2"])
  near(segments.reduce((s,v)=>s+v[key],0),ring[key],1e-12);

// At 45 degrees azimuth the supercritical transmitted lab-x dipole
// has P/S=-m i u (v+i u)/(v+i m² u). Check the signed circular signal.
const tiny=solve({...single,collection:{na:1.250001,inner_na:1.249999,
  span_deg:.001,azimuth_deg:45,analyzer:[0,0,1]}}).collection;
const u=.75,m=1.5,v2=m*m-1.25**2;
near(tiny.stokes_nm2[3]/tiny.s_nm2,2*m*u*(v2+m*m*u*u)/(v2+m**4*u*u));
near(tiny.selected_nm2/tiny.collected_nm2,(1+tiny.stokes_nm2[3]/tiny.collected_nm2)/2);
for(const [side,na,total] of [["upper",1,v.upper_nm2],["substrate",1.5,v.ordinary_nm2+v.supercritical_nm2]]) {
  const c=solve({...pair,collection:{side,na}}).collection;
  near(c.collected_nm2,total);
}
for(const bad of [{na:1.6},{na:1,span_deg:361},{na:.5,analyzer:[1,0,1]},
    {na:.7,stokes:[1,0,0,1]}]) {
  let failed=false;
  try { solve({...single,collection:bad}) } catch {failed=true}
  check(failed);
}

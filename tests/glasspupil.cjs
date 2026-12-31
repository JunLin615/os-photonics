"use strict";
const solve=require("../os_photonics/subvoxel.cjs");
const independent=require("../os_photonics/voxfocus.cjs");
const {prepare,focus}=require("../os_photonics/glasspupil.cjs");
const example={"task":"subvoxel","wavelength_nm":532,"substrate_n":1.5,"pitch_nm":20,"origin_nm":[0,0,32],"cells":[{"ijk":[0,0,0],"n":[1.5,0.02]},{"ijk":[2,1,1],"n":[1.7,0.03]}],"feedback_rtol":1e-10,"glass_pupil":{"na":1.4,"inner_na":0.8,"source":"synthetic","power_W":0.001,"origin_xy_nm":[9,15]},"collection":{"na":1.4,"inner_na":0.8,"analyzer":[1,0,0],"receive":{"source":"synthetic","origin_xy_nm":[9,15],"phase_rad":[0,1.57],"reference_sqrt_W":[0.0001,0]}}};
const {task,collection,glass_pupil,substrate_n,...device}=example;
function check(v) { if(!v) throw Error("glass pupil check failed"); }
const k=2*Math.PI/532,m=1.5;
for(const [inner_na,na] of [[0,.95],[.8,1.4],[1.1,1.45]]) {
  const q={...example,collection:{...collection,na,inner_na},glass_pupil:{...glass_pupil,na,inner_na}};
  const r=solve(q);
  check(r.status==="computed"&&r.collection.receive.status==="computed");
  const b0=r.beam;
  check(b0.status==="computed"&&Math.abs(b0.interference_error_W)<1e-15);
  check(Math.abs(b0.balance_error_W)<1e-15&&Math.abs(b0.absorbed_W-r.heat.power_W)<1e-20);
  if(inner_na>1) {
    check(b0.empty_transmitted_W===0&&b0.transmitted_cross_W===0&&b0.transmitted_W>0);
    check(Math.abs(b0.transmitted_W-r.upper_nm2*r.illumination.reference_W_m2*1e-18)<1e-20);
  }
  if(inner_na===.8) check(b0.transmitted_cross_W>1e-7&&b0.reflected_cross_W< -2e-7);
  // Reciprocity: direct overlap with the reciprocal illumination,
  // without complex conjugation, against an independent far-field integral.
  const E=focus(prepare(q),r.jones,k,m);
  let x=0,y=0;
  for(const p of r.moments) E.drive(p.center_nm).forEach(([u,v],i)=>{
    const [a,b]=p.moment_nm3[i];
    x+=a*u-b*v;
    y+=a*v+b*u;
  });
  const [a,b]=r.collection.receive.amplitude_nm;
  check(Math.hypot(a-x*k*k*m,b-y*k*k*m)<1e-10);
}
// Matched media, identical focus and independently integrated power.
const matched=solve({...device,substrate_n:1,glass_pupil:{...glass_pupil,na:.85,inner_na:0}});
const direct=independent({device,source:"synthetic",na:.85,power_W:.001,
  focus_nm:[9,15,0],radial:12,azimuth:32});
check(matched.status==="computed"&&direct.status==="converged");
check(Math.abs(matched.heat.power_W-direct.absorbed_W)<1e-16);
for(const key of ["transmitted_W","reflected_W"])
  check(Math.abs(matched.beam[key]-direct[key])<1e-15);
const poor=solve({...example,glass_pupil:{...glass_pupil,origin_xy_nm:[700,100],radial:4,azimuth:6}});
check(poor.status==="illumination_unresolved"&&poor.heat.status==="source_unresolved"&&poor.beam.status==="source_unresolved");

// Matched plane, full mode and a clipped sector. Empty amplitude is
// exactly -i sqrt(P * accepted solid-angle fraction) at a common origin.
for(const span_deg of [360,63]) {
  const r=solve({...device,substrate_n:1,glass_pupil:{...glass_pupil,na:.85,inner_na:0},
    collection:{...collection,side:"upper",span_deg,na:.85,inner_na:0}});
  const port=r.beam.receive;
  check(port.status==="computed");
  check(Math.abs(port.empty_sqrt_W[1]+Math.sqrt(.001*span_deg/360))<1e-13);
  if(span_deg===360) check(Math.abs(port.interference_W-r.beam.transmitted_cross_W)<1e-16);
  for(const frame of port.frames) {
    check(Math.abs(frame.plus_W+frame.minus_W-port.signal_W-1e-8)<1e-16);
    check(Math.abs(frame.plus_W-frame.minus_W-frame.balanced_W)<1e-16);
  }
}
const dark=solve({...example,collection:{...collection,na:.7,inner_na:0}});
check(dark.beam.receive.empty_W===0&&dark.beam.receive.signal_W===dark.collection.receive.signal_W);
const mixed=solve(example).beam.receive;
check(mixed.scattered_W>0&&mixed.change_W<0);

// Two total-field ports share one focused field. A power-only pupil
// keeps its position without silently inventing a reference amplitude.
{
  const assert=require('node:assert/strict')
  const collections=[collection,{na:1,side:'upper'},{...collection,na:.98,side:'upper'}]
  const multi=solve({...example,collection:undefined,collections})
  assert.equal(multi.beam.status,'computed')
  collections.forEach((c,i)=>{
    const single=solve({...example,collection:c})
    assert.deepEqual(multi.collections[i],single.collection)
    assert.deepEqual(multi.beam.receivers[i],single.beam.receive??null)
    if(c.receive) {
      const p=multi.beam.receivers[i]
      assert.equal(p.status,'computed')
      assert(Math.abs(p.signal_W-p.empty_W-p.interference_W-p.scattered_W)<1e-17)
    }
  })
  const failed=solve({...example,collection:undefined,collections,feedback_steps:0})
  assert.equal(failed.beam.receivers[0].status,'source_unresolved')
  assert.equal(failed.beam.receivers[1],null)
  assert.throws(()=>solve({...example,collection:undefined,
    collections:[{...collection,receive:{...collection.receive,irradiance_W_m2:1}}]}))
}

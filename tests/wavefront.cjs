const run = require("../os_photonics/cli.cjs");
const req = JSON.parse(run('{"task":"examples"}')).wavefront;
const solve = req=>JSON.parse(run(JSON.stringify(req))).result;
function near(a,b,tol=1e-13) {
  if (!(Math.abs(a-b)<tol)) throw Error(a+" differs from "+b);
}
const saddle = solve(req);
near(saddle.plane_removed.relative_axial_intensity,0);
near(saddle.plane_removed.rms_m,125e-9);
near(solve({...req,angle_deg:60}).plane_removed.relative_axial_intensity,0.5);
const plane = solve({...req,area_m2:[1e-6,2e-6,2e-6,4e-6],
  displacement_m:req.points_m.map(([x,y])=>[1e-9,0,1e-7+1e-4*x+2e-4*y])});
near(plane.gradient[0],2e-4);
near(plane.gradient[1],4e-4);
near(plane.plane_removed.rms_m,0,1e-20);
near(plane.plane_removed.relative_axial_intensity,1);

// A fixed reference removes the known phase. With the opposite
// displacement sign the two reflected phasors both become -1.
const matched={irradiance_W_m2:[1,1,3,3],reference_opd_m:saddle.opd_m};
const a=solve({...req,matched}).matched;
near(a.power_W,8e-6);near(a.amplitude[0],1);
near(solve({...req,matched,incident_z_sign:-1}).matched.amplitude[0],-1);
const err=[10,0,5,23].map(x=>x*1e-9);
const settings={...matched,reference_opd_m:saddle.opd_m.map(v=>.5*v)};
const region=solve({...req,matched:{...settings,opd_error_m:err}}).matched;
for(let signs=0;signs<16;signs++){
  const displacement_m=req.displacement_m.map(([x,y,z],i)=>[x,y,z+err[i]*((signs>>i)&1 ? .5 : -.5)]);
  const r=solve({...req,displacement_m,matched:settings}).matched;
  if(r.relative_power<region.power_interval[0]||r.relative_power>region.power_interval[1])
    throw Error("missed a corner");
}
for(const invalid of [{incident_z_sign:0},{matched:{irradiance_W_m2:[0,0,0,0]}},
  {matched:{...matched,opd_error_m:[0,-1,0,0]}}]){
  let rejected=false;
  try{solve({...req,...invalid})}catch{rejected=true}
  if(!rejected)throw Error("invalid matched trace accepted");
}

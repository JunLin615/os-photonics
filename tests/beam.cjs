const run = require("../os_photonics/cli.cjs");
const fixture = require("../examples/heat.json");
const ray = {band:"pump",wavelength_nm:532,angle_deg:0,polarization:"s"};
const request = {task:"beam",source:"synthetic",
  stack:{substrate_n:1,layers:[{n:[1,2],thickness_nm:1e6}]},
  rays:fixture.points_m.map((point_m,i)=>({...ray,point_m,power_W:2*fixture.power_W[i]}))};
const solve = req => JSON.parse(run(JSON.stringify(req))).result;
const output = solve(request);
function near(x,y) {
  if (!(Math.abs(x-y)<1e-12)) throw Error(x+" differs from "+y);
}
near(output.balance_error_W,0);
near(output.centroid_m[0],0.00075);
near(output.heat.total_W,fixture.total_W);
output.heat.power_W.forEach((p,i)=>near(p,fixture.power_W[i]));
if (JSON.stringify(output.heat.points_m)!==JSON.stringify(fixture.points_m)) throw Error("mapping");
const sampled = solve({...request,stack:undefined,
  rays:[request.rays[0],{...request.rays[1],angle_deg:1}],
  spectrum:{kind:"synthetic",source:"test",rows:[{...ray,R:0.8,T:0.2}]}});
near(sampled.bands.pump.uncovered_W,1.5);
near(sampled.bands.pump.transmission_bounds[0],0.05);
near(sampled.bands.pump.transmission_bounds[1],0.8);
if (sampled.heat!==null || sampled.samples[0].t!==null) throw Error("invented data");

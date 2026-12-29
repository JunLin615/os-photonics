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

const u = {...ray,polarization:"unpolarized",power_W:1};
const partial = solve({task:"beam",source:"synthetic",spectrum:{
  source:"synthetic",kind:"synthetic",rows:[{...u,T:0.7,sigma_T:0.02},
    {...u,wavelength_nm:550,R:0.4}]},
  rays:[u,{...u,wavelength_nm:550},{...u,polarization:"s"}]});
const band = partial.bands.pump;
near(band.uncovered_W,1);
near(band.unknown_T_W,2);
near(band.transmission_bounds[1],2.3/3);
near(band.reflection_bounds[1],1.7/3);
near(partial.samples[0].sigma_T,0.02);
if (partial.samples[0].R!==null) throw Error("inferred reflection");

const uncertainty = shared=>solve({task:"beam",summary:true,source:"synthetic",
  spectrum:{source:"synthetic",kind:"synthetic",rows:[
    {...u,T:0.8,sigma_T:0.05,shared_T:{zero:0.03}},
    {...u,wavelength_nm:550,T:0.4,sigma_T:0.06,shared_T:{zero:shared}}]},
  rays:[u,u,{...u,wavelength_nm:550}]}).bands.pump.uncertainty;
const correlated = uncertainty(0.06);
near(correlated.T.independent_rows_W,Math.hypot(0.1,0.06));
near(correlated.T.sigma_W,Math.hypot(0.08,0.12));
near(correlated.T.arbitrary_correlation_upper_W,0.16);
near(uncertainty(-0.06).T.sigma_W,0.08);
if (correlated.R.sigma_W!==null || band.uncertainty.T.sigma_W!==null) throw Error("missing data");
let bad = false;
try { uncertainty(0.07); } catch (e) { bad=/shared errors/.test(e.message); }
if (!bad) throw Error("inconsistent uncertainty");

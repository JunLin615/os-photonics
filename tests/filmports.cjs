const run = require("../os_photonics/cli.cjs");
const base = JSON.parse(run('{"task":"examples"}')).filmports;
const solve = req=>JSON.parse(run(JSON.stringify(req))).result;
function near(x,y,tol=1e-11) {
  if (!(Math.abs(x-y)<tol)) throw Error(x+" differs from "+y);
}
const glass = solve({...base,substrate_n:1.5,layers:[]});
near(glass.S[1][1][0],0.2);
near(glass.S[1][0][0],Math.sqrt(0.96));
near(glass.outgoing_W_m,2);
const plus = solve(base);
const minus = solve({...base,incident:[[1,0],[-1,0]]});
const left = solve({...base,task:"film"});
near((plus.absorbed_W_m+minus.absorbed_W_m)/2,2*left.A);
if (plus.absorbed_W_m < 100*minus.absorbed_W_m) throw Error("phase contrast lost");
for (const polarization of ["s","p"]) {
  const data = {...base,polarization,angle_deg:40,substrate_n:1.5,
    layers:[...base.layers,{n:1.2,thickness_nm:20},{n:[1.7,0.2],thickness_nm:35}]};
  const both = solve({...data,incident:[[0.2,-0.4],[0.1,0.7]]});
  near(both.balance_error_W_m,0);
  near(both.layer_W_m[1],0);
  near(both.reciprocity_error,0);
  const back = solve({...data,incident:[[0,0],[1,0]]});
  const flipped = solve({...data,task:"film",angle_deg:back.rear_angle_deg,
    incident_n:1.5,substrate_n:1,layers:data.layers.slice().reverse()});
  back.layer_W_m.forEach((p,i)=>near(p,flipped.fields.at(-1-i).A));
}

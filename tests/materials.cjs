const run = require("../os_photonics/cli.cjs");
const solve = r=>JSON.parse(run(JSON.stringify(r))).result;
const test = JSON.parse(run('{"task":"examples"}')).materials;
const n = test.material;
function near(x,y,tol=1e-11) {
  if (!(Math.abs(x-y)<tol)) throw Error(x+" differs from "+y);
}
const s = solve(test).samples[0];
near(s.index[0],1.5);
near(s.group_index,1.5+1.25/36);
const delay = solve({task:"delay",wavelength_nm:500,polarization:"s",relative_step:1e-4,
  incident_n:n,substrate_n:n,layers:[{n,thickness_nm:1000}]});
near(delay.t.gd_fs,1000*s.group_index/299.792458,1e-8);
const loss = {...n,model:"lorentz",terms:[[0.4,500,0.1]]};
const resonance = solve({...test,material:loss}).samples[0];
near(resonance.epsilon_r[0],1);
near(resonance.epsilon_r[1],4);
const optical = solve({task:"film",wavelength_nm:500,polarization:"s",
  substrate_n:1,layers:[{n:loss,thickness_nm:1e5}]});
near(optical.T,0);
near(optical.R+optical.A,1);
for (const material of [{...n,terms:[[1,250000]]},{...n,valid_nm:[600,800]}]) {
  let rejected = false;
  try {solve({...test,material});} catch (e) {rejected=true;}
  if (!rejected) throw Error("accepted invalid dispersion");
}

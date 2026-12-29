const run = require("../os_photonics/cli.cjs");
const req = require("../examples/thermo.json");
const solve = request => JSON.parse(run(JSON.stringify(request))).result;
const {samples} = solve(req);
function near(x,y) {
  if (!(Math.abs(x-y)<1e-12)) throw Error(x+" differs from "+y);
}
near(samples[0].response.r[0],-0.2);
near(samples[0].reference_r[0],0.2);
near(samples[2].layers[0].n,1.501);
near(samples[2].layers[0].thickness_nm,100.01);
if (samples[1]!==null) throw Error("filled missing sample");
let rejected = false;
try { solve({...req,points_m:req.points_m.slice().reverse()}); }
catch (err) { rejected = /projection/.test(err.message); }
if (!rejected) throw Error("wrong surface mapping");

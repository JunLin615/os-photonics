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

const hot=require("../examples/thermal_planes.json")
const warm=solve(hot).samples
near(warm[0].reference_r[0],.2)
near(warm[2].layers[0].n[0],1.6)
near(warm[2].layers[0].n[1],.02)
near(warm[2].layers[0].thermal_sample.upper_weight,.5)
near(warm[2].response.A,.04536535429335)
for(const patch of [
  x=>{x.surface.temperature_K[1]=321},
  x=>{x.wavelength_nm=511},
  x=>{x.stack.layers[0].dn_dK=0},
  x=>{x.stack.layers[0].thermal_index.planes.reverse()}
]){
  const invalid=JSON.parse(JSON.stringify(hot))
  patch(invalid)
  let failed=false
  try{solve(invalid)}catch{failed=true}
  if(!failed)throw Error("accepted ambiguous or uncovered thermal medium")
}

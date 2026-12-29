const run = require("../os_photonics/cli.cjs");
const examples = JSON.parse(run('{"task":"examples"}'));
const base = examples.collect;
const solve = req=>JSON.parse(run(JSON.stringify(req))).result;
function near(x,y) {
  if (!(Math.abs(x-y)<1e-10)) throw Error(x+" differs from "+y);
}
for (const task of ["grating","tm","lattice"]) {
  const device = examples[task];
  const solution = solve(device);
  const req = {...base,device};
  const n = device.substrate_n ?? 1;
  const full = solve({...req,na:n});
  near(full.collected_W,2*solution.T);
  near(full.collection_balance_W,0);
  const central = solve({...req,na:0});
  near(central.collected_W,2*solution.orders.find(o=>!o.m && !o.n).T);
  const axis = [device.wavelength_nm/device.period_nm/n,0,0];
  axis[2] = Math.sqrt(1-axis[0]**2);
  const selected = solve({...req,na:0.01,axis});
  near(selected.orders.filter(o=>o.accepted).length,1);
  near(selected.collected_W,2*solution.orders.find(o=>o.m===1 && !o.n).T);
  const back = solve({...req,na:1,axis:[0,0,-1],side:"reflection"});
  near(back.collected_W,2*solution.R);
}
let blocked = false;
try { solve({...base,device:{...base.device,harmonics:0}}); }
catch (e) { blocked=/harmonics/.test(e.message); }
if (!blocked) throw Error("accepted truncated order coverage");

// Diagonal incidence has a smaller projection onto either lattice
// vector. A radial one-dimensional estimate incorrectly rejects it.
const diagonal = {...examples.lattice,period_nm:640,angle_deg:45,azimuth_deg:45};
const diag = solve({...base,device:diagonal,na:1});
near(diag.collected_W,2*solve(diagonal).T);

// With 1100 nm along y, the omitted second y order has |ky/k0|<1.
// A narrow detector cannot fix the incomplete device calculation.
const wide = {...examples.lattice,period_y_nm:1100};
let missed = false;
try { solve({...base,device:wide,na:0}); }
catch(e) { missed=/harmonics/.test(e.message); }
if (!missed) throw Error("missed propagating y orders");
const rectangle = {...examples.lattice,period_y_nm:820};
const y = rectangle.wavelength_nm/rectangle.period_y_nm;
const onlyY = solve({...base,device:rectangle,axis:[0,y,Math.sqrt(1-y*y)],na:0.001});
const keep = onlyY.orders.filter(o=>o.accepted);
near(keep.length,1);
near(keep[0].m,0);
near(keep[0].n,1);
near(onlyY.collected_W,2*solve(rectangle).orders.find(o=>!o.m && o.n===1).T);

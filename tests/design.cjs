const run = require("../os_photonics/cli.cjs");
const solve = req=>JSON.parse(run(JSON.stringify(req))).result;
const input = JSON.parse(run('{"task":"examples"}')).design;
const result = solve(input);
function near(x,y) {
  if (!(Math.abs(x-y)<1e-12)) throw Error(x+" differs from "+y);
}
const nominal = result.evaluated[0].cases[0].metrics[0];
near(nominal.mean,0.928);
near(nominal.worst,0.64);
near(nominal.worst_index,1);
if (result.feasible.join()!=="D300,D150") throw Error("wrong mean ranking");
const strict = solve({...input,targets:[{...input.targets[0],reduction:"worst"}]});
if (strict.feasible.join()!=="D300") throw Error("missed individual failure");
const shifted = solve({...input,scenarios:[{id:"shift",delta_nm:[60]}]});
if (shifted.evaluated[1].process_compatible) throw Error("missed infeasible batch");
const blocked = solve({...input,targets:[{...input.targets[0],direction:"min",
  quantity:"R",limit:0.01}]});
if (blocked.feasible.join()!=="D300") throw Error("wrong reflectance direction");

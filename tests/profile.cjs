const run = require("../os_photonics/cli.cjs");
const example = JSON.parse(run('{"task":"examples"}')).profile;
const solve = req=>JSON.parse(run(JSON.stringify(req))).result;
const probe = example.probes[0];
const holdout = {...example.observations[0],...probe,id:"b",split:"holdout"};
const result = solve({...example,observations:[...example.observations,holdout],
  bounds_nm:[109,356]});
function near(x,y,tol=1e-6) {
  if (!(Math.abs(x-y)<tol)) throw Error(x+" differs from "+y);
}
near(result.retained.length,2);
near(result.minima[0].thickness_nm,150);
near(result.minima[1].thickness_nm,300);
near(result.predictions[0].span,0.36);
near(result.scores.find(s=>s.index===0).holdout_chi2,1296);
near(result.scores.find(s=>s.index===1).holdout_chi2,0);
const flat = solve({...example,materials:[{id:"air",n:1}]});
if (!flat.diagnostics[0].flat_grid) throw Error("missing degeneracy");
near(flat.thickness_nm[0].span,250);
const edge = solve({...example,bounds_nm:[156,180]});
near(edge.minima[0].thickness_nm,156);

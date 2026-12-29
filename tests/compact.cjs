const run = require("../os_photonics/cli.cjs");
const solve = x=>JSON.parse(run(JSON.stringify(x)));
const request = solve({task:"examples"}).convergence;
const paths = [["TE","status"],["TM","reasons"],["TE","grids",0,"R"]];
const input = {task:"select",request,paths,id:"synthetic-grid",echo:false};
const [full,summary] = solve([request,input]);
if (summary.input || summary.id!==input.id ||
    JSON.stringify(summary.selected.map(s=>s.value))!==JSON.stringify([
      full.result.TE.status,full.result.TM.reasons,full.result.TE.grids[0].R]))
  throw Error("selection changed solver values");
for (const change of [{id:""},{request:input},{paths:[["TE","grids","0"]]},
  {paths:[["TM","absent"]]},{paths:[[]]}]) {
  let rejected = false;
  try { solve({...input,...change}); } catch { rejected = true; }
  if (!rejected) throw Error("missing field or id silently accepted");
}
const compact = require("../os_photonics/compact.cjs");
let failed = false;
try {
  compact({...input,paths:[["R"]]}, {convergence:()=>()=>({R:0,field:[NaN]})});
} catch(e) { failed = e.message==="nonfinite result"; }
if (!failed) throw Error("invalid field hidden by selection");

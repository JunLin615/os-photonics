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

const assert = require("node:assert/strict");
assert.ok(!("products" in result));
const exported = solve({...input,export_cases:true,targets:[{...input.targets[0],reduction:"worst"}],
  scenarios:[{id:"shift",delta_nm:[60]}]});
assert.equal(exported.products.length,3);
assert.equal(exported.products[0].meets_limits,false);
assert.deepEqual(exported.products.map(p=>JSON.parse(p.id)),
  [["D150","nominal"],["D150","shift"],["D300","nominal"]]);
const layer = input.candidates[0].stack.layers[0];
const plate = {...input,export_cases:true,
  candidates:[{id:"plate",stack:{substrate_n:1.5,substrate_thickness_nm:500000,coherence:0,
    layers:[layer,{...layer,material_id:"L",n:1.45}],back_layers:[layer]}}],
  allowed_materials:["H","L"],
  scenarios:[{id:"run",relative:.1,material_relative:{H:-.1},delta_nm:[0,1,2]}]};
const replay = solve(plate).products[1].stack;
near(replay.layers[0].thickness_nm,148.5);
near(replay.layers[1].thickness_nm,166);
near(replay.back_layers[0].thickness_nm,150.5);
assert.throws(()=>solve({...plate,scenarios:[{id:"bad",material_relative:{X:.1}}]}));

// Shared drift across both faces, different offsets and an exchanged box.
const job = {...plate,task:'refine',stack:plate.candidates[0].stack,
  quantum_nm:0.5,max_evaluations:12,holdout_targets:plate.targets,
  scenarios:[...plate.scenarios,{id:'other',relative:.1,material_relative:{L:-.1},delta_nm:[0,1,2]}]};
delete job.candidates;
for (const exchange of [undefined,{layer_radius_nm:[1,2,3],rounds:2,corner_audit:true}]) {
  const output = solve({...job,exchange});
  const final = output.quantized??output;
  assert.equal(output.products.length,exchange?27:3);
  const audit = solve({...plate,scenarios:[],export_cases:false,candidates:output.products});
  for (const [i,p] of output.products.entries()) {
    assert.equal(p.condition,final.training.cases[i].condition);
    assert.deepEqual(audit.evaluated[i].cases[0].metrics,final.training.cases[i].metrics);
    assert.equal(p.meets_limits,audit.evaluated[i].meets_limits);
  }
  const d = final.stack.layers[0].thickness_nm;
  near(output.products[1].stack.layers[0].thickness_nm,d*.99);
  near(output.products[2].stack.layers[0].thickness_nm,d*1.1);
  assert.deepEqual(final.training,final.holdout);
}
assert.throws(()=>solve({...job,scenarios:[{id:'zero',material_relative:{H:-1}}]}));

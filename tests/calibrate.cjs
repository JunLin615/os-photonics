const run = require("../os_photonics/cli.cjs");
const solve = req => JSON.parse(run(JSON.stringify(req))).result;
const sample = {wavelength_nm:600, angle_deg:0, polarization:"s", weight:1};
const row = {split:"fit", id:"a", kind:"synthetic", specimen:"witness", instrument:"ideal",
  quantity:"R", value:0, sigma:0.01, source:"Airy", samples:[sample]};
const probe = {quantity:"R", samples:[{...sample,wavelength_nm:400}]};
const request = {task:"calibrate", delta_chi2:1,
  process:[{min_nm:1,max_nm:350,allowed:["H"]}],
  candidates:[150,300,75,450].map(thickness_nm=>({
    substrate_n:1, layers:[{n:2,material:"H",thickness_nm}]})),
  observations:[row,{...row,...probe,split:"holdout",id:"b"}],probes:[probe]};
const result = solve(request);
function near(x,y) {
  if (!(Math.abs(x-y)<1e-10)) throw Error(x+" differs from "+y);
}
near(result.retained.length,2);
near(result.thickness_nm[0].span,150);
near(result.predictions[0].span,0.36);
near(result.rejected[0].index,3);
near(result.scores.find(s=>s.index===0).holdout_chi2,1296);
near(result.scores.find(s=>s.index===1).holdout_chi2,0);
const mixed = {...probe,samples:[...probe.samples,{...sample,weight:3}]};
near(solve({...request,probes:[mixed]}).predictions[0].span,0.09);

const associated = {...request,observations:[
  {...row,value:0.01},{...row,id:"c",value:0.02},request.observations[1]],
  correlations:{fit:{order:["c","a"],matrix:[[1,0.5],[0.5,1]]}}};
const score = req=>solve(req).scores.find(s=>s.index===0).fit_chi2;
near(score(associated),4);
near(score({...associated,correlations:{}}),5);
near(score({...associated,observations:associated.observations.slice().reverse()}),4);
for (const order of [["a","c"],["a","b"]]) {
  let rejected=false;
  try {
    score({...associated,correlations:{fit:{order,matrix:[[1,1],[1,1]]}}});
  } catch(e) { rejected=/correlation/.test(e.message); }
  if (!rejected) throw Error("accepted singular or leaked correlation");
}

// At 600 nm a half-rate witness has a quarter wave on n=1.5,
// R = ((2^2-1.5)/(2^2+1.5))^2. The product is on air at full rate.
const witness = {id:"witness",source:"synthetic",substrate_n:1.5,layers:[{index:0,scale:0.5}]};
const part = {id:"part",source:"synthetic",substrate_n:1,layers:[{index:0,scale:1}]};
const transfer = {...request,specimens:[witness,part],
  observations:[{...row,value:25/121},{...request.observations[1],specimen:"part",value:0.36}],
  probes:[{...probe,specimen:"part"}]};
const selected = solve(transfer);
near(selected.retained.length,1);
near(selected.retained[0],0);
near(selected.scores[0].fit_chi2,0);
near(selected.scores[0].holdout_chi2,0);
near(selected.predictions[0].min,0.36);
const conflict = solve({...transfer,observations:[transfer.observations[0],
  {...transfer.observations[1],value:0}]});
near(conflict.retained[0],0);
near(conflict.scores[0].holdout_chi2,1296);
const partial = {...transfer,process:[],candidates:transfer.candidates.map(c=>
  ({...c,layers:[{n:2.2,thickness_nm:40},...c.layers]})),
  specimens:[witness,part].map(s=>({...s,layers:[{...s.layers[0],index:1}]}))};
near(solve(partial).scores[0].fit_chi2,0);
for (const specimens of [[part],[witness,part,part],...[
  [{index:0,scale:0}], [{index:1,scale:1}], [...part.layers,...part.layers]
].map(layers=>[witness,{...part,layers}])]) {
  let rejected=false;
  try { solve({...transfer,specimens}); } catch(e) { rejected=e instanceof RangeError; }
  if (!rejected) throw Error("accepted invalid witness mapping");
}

// Three thicknesses all have R=0 at 600 nm. At 400 nm candidates
// 150 and 450 coincide. At 900 nm 150 and 300 coincide.
const options = [600,400,900].map(wavelength_nm=>({
  quantity:"R",sigma:0.01,samples:[{...sample,wavelength_nm}]}));
const threeFilms = {task:"calibrate",observations:[row],delta_chi2:1e-8,
  candidates:[150,300,450].map(thickness_nm=>({substrate_n:1,layers:[{n:2,thickness_nm}]})),
  probes:options};
const plan = (count,max_sets)=>solve({...threeFilms,probe_plan:{count,max_sets}}).probe_plan;
near(plan(1,3).min_separation,0);
const pair = plan(2,3);
near(pair.min_separation,100*27/91);
near(pair.evaluated,3);
if (pair.selected.join()!=="1,2") throw Error("failed to separate films");
if (plan(2,2).status!=="over_budget") throw Error("exceeded study budget");
const challenged=solve({...threeFilms,probe_plan:{count:2,max_sets:3},
  observations:[row,{...row,...probe,id:"held",split:"holdout",value:0.36}]});
near(challenged.probe_plan.min_separation,pair.min_separation);
near(challenged.retained.length,3);

const canonical={...request,candidates:request.candidates.map(stack=>({
  ...stack,layers:stack.layers.map(({material,...l})=>({...l,material_id:material}))
}))}
near(solve(canonical).retained.length,2)
canonical.candidates[0].layers[0].material='other'
let labelConflict=false
try { solve(canonical) } catch (e) { labelConflict=e.message.includes('Conflicting') }
if (!labelConflict) throw Error('conflicting material labels must fail')

// Correlation order is by probe ID. Its selected submatrix is marginal.
const tagged=options.map((p,i)=>({...p,id:"p"+i}))
const correlated=(matrix,count=2)=>solve({...threeFilms,probes:tagged,
  probe_plan:{count,max_sets:3,correlation:{order:["p2","p0","p1"],matrix}}}).probe_plan
const shared=[[1,0,.6],[0,1,0],[.6,0,1]]
near(correlated(shared).min_separation,pair.min_separation/.8)
near(correlated(shared,1).min_separation,0)
near(correlated([[1,0,0],[0,1,0],[0,0,1]]).min_separation,pair.min_separation)
for (const matrix of [[[1,0,0],[0,1,.5],[0,0,1]],[[1,.8,.8],[.8,1,-.8],[.8,-.8,1]]]) {
  let rejected=false
  try { correlated(matrix,1) } catch(e) { rejected=e.message.includes("correlation") }
  if (!rejected) throw Error("invalid global correlation accepted")
}

// Opposite correlations straddle the uncorrelated minimum for a pair
// differing in just one of the two probes. Endpoints alone overstate it.
const segmentPlan = {count:2,max_sets:3,correlation:{order:["p2","p0","p1"],matrix:shared},
  correlation_end:{order:["p0","p1","p2"],matrix:[[1,0,0],[0,1,-.6],[0,-.6,1]]}}
const segmentCase={...threeFilms,probes:tagged,probe_plan:segmentPlan}
const robust=solve(segmentCase).probe_plan
near(robust.min_separation,pair.min_separation)
near(robust.optimal_upper,pair.min_separation)
near(robust.limiting.mixture,.5)
if (solve({...segmentCase,probe_plan:{...segmentPlan,max_sets:2}}).probe_plan.status!=="over_budget")
  throw Error("ignored segment enumeration budget")
for (const bad of [{...segmentPlan,correlation:null},
                   {...segmentPlan,correlation_end:{...segmentPlan.correlation_end,matrix:[[1]]}}]) {
  let rejected=false
  try { solve({...segmentCase,probe_plan:bad}) } catch (e) { rejected=e instanceof RangeError }
  if (!rejected) throw Error("invalid segment accepted")
}

const bias={order:["p2","p0","p1"],coefficients:[0,0,0]}
const biased=(shared_bias)=>solve({...segmentCase,probe_plan:{...segmentPlan,shared_bias}}).probe_plan
near(biased(bias).min_separation,robust.min_separation)
const single=solve({...threeFilms,candidates:threeFilms.candidates.slice(0,2),probes:[tagged[1]],
  probe_plan:{count:1,max_sets:1,shared_bias:{order:["p1"],coefficients:[.2]}}}).probe_plan
near(single.min_separation,0)
near(Math.abs(single.limiting.bias_difference),1.8)
for (const bad of [{...bias,order:["p1","p2","x"]},{...bias,coefficients:[0,0]}]) {
  let rejected=false
  try { biased(bad) } catch(e) { rejected=e instanceof RangeError }
  if (!rejected) throw Error("invalid shared bias accepted")
}

const reference={...row,id:"main",value:.05,sigma:.01}
const heldBias={...reference,id:"held",split:"holdout",value:-.05}
const studyBias={...threeFilms,observations:[reference,heldBias],delta_chi2:1,
  observation_bias:{order:["held","main"],coefficients:[.1,.1]}}
const resultBias=solve(studyBias).scores[0]
near(resultBias.bias.fit_best,.5)
near(resultBias.bias.compatible[0],.4)
near(resultBias.bias.compatible[1],.6)
near(resultBias.holdout_chi2,100)
near(resultBias.bias.holdout.min,81)
near(resultBias.bias.holdout.max,121)
const flatBias=solve({...studyBias,observations:[reference],
  observation_bias:{order:["main"],coefficients:[0]}}).scores[0]
if (flatBias.holdout_chi2!==null || flatBias.bias.compatible.join()!=="-1,1")
  throw Error("flat fit profile")

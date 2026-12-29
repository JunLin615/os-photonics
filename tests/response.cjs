const run = require("../os_photonics/cli.cjs");
const solve = req => JSON.parse(run(JSON.stringify(req))).result;
const channel = {angle_deg:0,polarization:"s"};
const request = {task:"response",source:"synthetic",channels:[channel],wavelengths_nm:[400,600],
  device:{task:"film",substrate_n:1,layers:[{n:2,thickness_nm:150}]}};
const spectrum = solve(request);
const ray = {...channel,band:"test",power_W:1};
const r = solve({task:"beam",source:"test",spectrum,
  rays:[{...ray,wavelength_nm:500},{...ray,wavelength_nm:399},
    {...ray,wavelength_nm:600,angle_deg:1}]});
function near(x,y) {
  if (!(Math.abs(x-y)<1e-10)) throw Error(x+" differs from "+y);
}
near(r.bands.test.uncovered_W,2);
near(r.samples[0].R,0.18);
const s = Math.sin(1.2*Math.PI)**2;
const airy = 9*s/(16+9*s);
near(r.samples[0].midpoint_error.R,Math.abs(airy-0.18));
const slab = slices=>solve({...request,device:{task:"grating",period_nm:350,thickness_nm:120,
  ridge_n:1,groove_n:1,fill:0.5,substrate_n:1,harmonics:1,slices}});
const coarse = slab(50), fine = slab(250);
near(fine.rows[0].T,1);
if (!(fine.rows[0].R < coarse.rows[0].R/100)) throw Error("grid refinement failed");

const mixed = slices=>solve({...request,channels:[channel,{...channel,polarization:"p"}],
  device:{task:"grating",period_nm:350,thickness_nm:120,
    ridge_n:1.5,groove_n:1.5,fill:0.5,substrate_n:1.5,harmonics:1,slices}});
const errors = n=>mixed(n).rows.map(row=>Math.abs(row.T-0.96));
const low = errors(100);
errors(200).forEach((e,i)=>{
  if (!(e<low[i]/3.9 && e<4e-6)) throw Error("Fresnel convergence failed");
});

const adaptive = {atol:0.001,max_step_nm:20,max_depth:10};
const table = solve({...request,adaptive});
near(table.unresolved_intervals,0);
if (table.rows.length<=2) throw Error("no refinement");
const check = solve({task:"beam",source:"synthetic",spectrum:table,
  rays:Array.from({length:81},(_,i)=>({...ray,wavelength_nm:401.1+2.45*i}))});
for (const [i,r] of check.samples.entries()) {
  const sin2 = Math.sin(600*Math.PI/(401.1+2.45*i))**2;
  if (Math.abs(r.R-9*sin2/(16+9*sin2))>adaptive.atol) throw Error("off-grid Airy discrepancy");
}
const short = solve({...request,adaptive:{...adaptive,max_depth:0}});
near(short.unresolved_intervals,1);
const blocked = solve({task:"beam",source:"synthetic",spectrum:short,
  rays:[{...ray,wavelength_nm:400},{...ray,wavelength_nm:501}]});
near(blocked.bands.test.uncovered_W,1);

// A grazing exterior order at the midpoint spoils the interval but
// not the two knots. The power curve for a weak uniform film is nearly flat.
const guarded = {...request,adaptive:{...adaptive,max_step_nm:250},
  grid:{harmonics:[1,2,3],slices:[8,16,32],power_atol:0.01,amplitude_atol:0.01},
  device:{task:"grating",period_nm:500,thickness_nm:50,fill:0.5,ridge_n:1.05,groove_n:1.05}};
const edge = solve(guarded);
near(edge.unresolved_knots,0);
near(edge.unresolved_intervals,1);
if (!edge.rows[0].sampling.probes[1].grid.reasons.includes("exterior_cutoff"))
  throw Error("missing cutoff evidence");
const use = spectrum=>solve({task:"beam",source:"synthetic",spectrum,
  rays:[400,501,600].map(wavelength_nm=>({...ray,wavelength_nm}))}).bands.test;
near(use(edge).uncovered_W,1);
const smooth = {...guarded,device:{...guarded.device,period_nm:300}};
near(use(solve(smooth)).uncovered_W,0);
const strict = solve({...smooth,grid:{...guarded.grid,amplitude_atol:1e-12}});
near(strict.unresolved_knots,2);
near(use(strict).uncovered_W,3);

// Every quarter probe is a full resonance but 512.5 nm is not.
{
  const resonant={task:"response","device":{"task":"film","substrate_n":1,"layers":[{"n":4,"thickness_nm":664125}]},"source":"synthetic alias","channels":[{"angle_deg":0,"polarization":"s"}],"wavelengths_nm":[500,600],"adaptive":{"atol":0.02,"max_depth":0,"max_step_nm":100}}
  const probe={...ray,wavelength_nm:512.5}
  const sample=spectrum=>solve({task:'beam',source:'synthetic',spectrum,rays:[probe]}).bands.test
  const actual=solve({...resonant.device,...channel,wavelength_nm:512.5})
  near(sample(solve(resonant)).transmitted_W,1)
  near(actual.T,0.5213572344854953)
  resonant.adaptive.enclose=true
  const refused=sample(solve(resonant))
  near(refused.uncovered_W,1)
  near(refused.enclosed_T[1]-refused.enclosed_T[0],1)
  const plate={task:'backside',substrate_n:1.52,substrate_thickness_nm:1e6,
    coherence:0,layers:[{n:2,thickness_nm:80}]}
  const table=solve({...resonant,device:plate,adaptive:{...resonant.adaptive,max_depth:10}})
  const check=sample(table)
  const exact=solve({...plate,...channel,wavelength_nm:512.5})
  if (!(check.uncovered_W===0 && check.enclosed_T[0]<=exact.T && check.enclosed_T[1]>=exact.T))
    throw Error('interpolated power lacks coverage')
}

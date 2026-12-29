'use strict';
const solve=require('../os_photonics/inverse.cjs');
const film=require('../os_photonics/film.cjs');
function near(a,b,tol=1e-10) {
  if (!Number.isFinite(a)||Math.abs(a-b)>tol) throw Error('expected '+b+', got '+a);
}
function check(ok) { if (!ok) throw Error('inverse assertion failed'); }
function row(id,wavelength_nm,quantity,value,split='fit',angle_deg=0,polarization='s') {
  return {id,source:'synthetic',kind:'synthetic',specimen:'A',instrument:'ideal',
    split,quantity,value,sigma:0.005,samples:[{weight:1,wavelength_nm,angle_deg,polarization}]};
}
const stack={substrate_n:1.52,layers:[{material:'synthetic'}]};
const truth={...stack,layers:[{n:[1.95,0.075],thickness_nm:95}]};
const observations=[
  row('a',450,'R',0),row('b',550,'T',0,'fit',35,'p'),
  row('c',630,'T',0,'fit',55),row('d',785,'R',0,'fit',50),
  row('e',700,'R',0,'holdout',20)
];
for (const r of observations) r.value=film({...truth,...r.samples[0]})[r.quantity];
const request={stack,layer:0,observations,delta_chi2:1,refinement_steps:3,starts:3,
  grid:{n:[1.8,1.9,2,2.1],k:[0,0.05,0.1],thickness_nm:[80,90,100,110]}};
const joint=solve(request);
near(joint.best.n,1.95);
near(joint.best.k,0.075);
near(joint.best.thickness_nm,95);
near(joint.best.holdout_chi2,0);
check(joint.conditioning.rank===3 && joint.conditioning.condition_number>1);
check(joint.traces[0][0].fit_chi2>joint.best.fit_chi2);
const altered=solve({...request,observations:observations.map(r=>r.split==='fit'?r:{...r,value:1})});
check(JSON.stringify(joint.traces)===JSON.stringify(altered.traces));
check(altered.best.holdout_chi2>100 && altered.retained.length===joint.retained.length);

// An air-spaced n=2 layer is reflectionless every 150 nm at 600 nm.
// The extra 400 nm probe separates the two retained half-wave orders.
const probe=row('test',400,'R',0,'holdout');
const ambiguous=solve({...request,stack:{substrate_n:1,layers:[{}]},
  grid:{n:[1.8,2,2.2],k:[0,0.1],thickness_nm:[125,150,175,275,300,325]},
  observations:[row('fit',600,'R',0),probe],probes:[probe],
  delta_chi2:1e-12,refinement_steps:0});
near(ambiguous.retained.length,2);
near(ambiguous.ranges.thickness_nm.span,150);
near(ambiguous.predictions[0].span,0.36);
check(ambiguous.conditioning.condition_number===null && ambiguous.conditioning.rank<=1);
check(ambiguous.retained.some(c=>c.holdout_chi2>1000));

// At index matching dT/dk = -4 pi d / lambda as k approaches zero.
// Two equally sensitive observations with correlation rho scale the
// whitened sensitivity by sqrt(2/(1+rho)).
const correlated=solve({...request,stack:{substrate_n:1,layers:[{material:'A'}]},
  grid:{n:[1],k:[0,0.1],thickness_nm:[100,200]},refinement_steps:1,
  process:[{allowed:['A'],min_nm:100,max_nm:100}],
  observations:[row('x',600,'T',1),row('y',600,'T',1)],
  correlations:{fit:{order:['y','x'],matrix:[[1,0.6],[0.6,1]]}}});
near(correlated.rejected_grid.length,2);
near(correlated.conditioning.singular_values[0],
  (4*Math.PI*100/600)*0.1/0.005*Math.sqrt(2/1.6),1e-4);
near(correlated.conditioning.condition_number,1);
check(correlated.conditioning.on_boundary.includes('k'));
for (const invalid of [{grid:{...request.grid,k:[-0.1,0]}},{starts:0},{layer:1},
    {grid:{...request.grid,n:[2,2]}},{refinement_steps:-1}]) {
  let threw=false;
  try { solve({...request,...invalid}); } catch { threw=true; }
  check(threw);
}

// A 75 nm witness on glass is equally consistent with a 100 nm product
// at 3/4 rate or a 150 nm product at half rate. Never fit the product here.
const product={...row('part',400,'R',0.36,'holdout'),specimen:'P'};
const mapped=scale=>solve({stack:{substrate_n:1,layers:[{}]},layer:0,
  grid:{n:[2],k:[0],thickness_nm:[100,150]},delta_chi2:1e-8,refinement_steps:2,
  observations:[row('witness',600,'R',25/121),product],probes:[product],
  specimens:[{id:'A',source:'synthetic',substrate_n:1.5,layers:[{index:0,scale}]},
             {id:'P',source:'synthetic',substrate_n:1,layers:[{index:0,scale:1}]}]});
const halfRate=mapped(0.5), threeQuarter=mapped(0.75);
near(halfRate.best.thickness_nm,150);
near(threeQuarter.best.thickness_nm,100);
near(halfRate.best.fit_chi2,0);
near(threeQuarter.best.fit_chi2,0);
near(halfRate.best.holdout_chi2,0);
near(threeQuarter.best.holdout_chi2,5184);
near(halfRate.predictions[0].min,0.36);
near(threeQuarter.predictions[0].max,0);
const thinWitness=solve({...request,stack:{substrate_n:1,layers:[{}]},
  grid:{n:[1],k:[0,0.1],thickness_nm:[100]},refinement_steps:0,
  observations:[row('only',600,'T',1)],
  specimens:[{id:'A',source:'synthetic',substrate_n:1,layers:[{index:0,scale:0.5}]}]});
near(thinWitness.conditioning.singular_values[0],(4*Math.PI*50/600)*0.1/0.005,1e-4);

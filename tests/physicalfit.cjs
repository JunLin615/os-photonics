"use strict"
const fit=require("../os_photonics/physicalfit.cjs")
const cases=require("../os_photonics/examples.cjs")
const q=JSON.parse(JSON.stringify(cases.physicalfit))
const check=ok=>{if(!ok)throw Error("physical fit")}
const near=(a,b,e=1e-7)=>check(Math.abs(a-b)<e)
const r=fit(q)
check(r.original.status==="nonphysical"&&r.original.passive&&!r.original.completely_positive)
near(r.original.fit_chi2,0)
near(r.lower_chi2,16e4/27)
near(r.fit_chi2,r.lower_chi2)
near(r.holdout_chi2,0)
for(let i=0;i<4;i++)near(r.matrix[i][i],[1,1/3,1/3,-1/3][i])
q.observations[0].sigma_W=.006
const partial=fit({...q,max_steps:1}),full=fit(q)
check(partial.status==="budget"&&full.status==="bounded"&&full.steps>0)
check(partial.lower_chi2<=full.fit_chi2&&partial.fit_chi2>full.fit_chi2)
check(full.fit_chi2-full.lower_chi2<=.001&&full.physics.passive&&full.physics.completely_positive)
q.observations.at(-1).power_W=.9
const changed=fit(q)
near(changed.fit_chi2,full.fit_chi2)
check(changed.holdout_chi2>full.holdout_chi2)
check(fit({...q,observations:q.observations.slice(1)}).status==="rank_deficient")
const clean=fit(cases.mueller)
near(clean.fit_chi2,0)
near(clean.matrix[0][0],.5)
// Demand gain above one. Symmetric analyzer pairs cannot explain it
// with diattenuation. Optimum is unit gain with zero polarization.
for(const o of q.observations){o.sigma_W=.01;o.power_W=.55}
const gain=fit(q)
near(gain.fit_chi2,400)
near(gain.physics.max_gain,1)

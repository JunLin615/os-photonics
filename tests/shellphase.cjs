"use strict";
const shellimage=require("../os_photonics/shellimage.cjs");
const shellphase=require("../os_photonics/shellphase.cjs");
function check(ok) { if (!ok) throw Error("shellphase check failed") }
function near(a,b,tol) { if (!(Math.abs(a-b)<=tol)) throw Error(a+" vs "+b) }

function synthesize(input) {
  // Independent 5-point Gauss quadrature over each pixel dimension.
  // Directly sum |E + R exp(i phase)|², without interferogram.
  const a=Math.sqrt((5-2*Math.sqrt(10/7))/9),b=Math.sqrt((5+2*Math.sqrt(10/7))/9);
  const x_m=[-b,-a,0,a,b].map(v=>v*1e-6);
  const A=(322+13*Math.sqrt(70))/900,B=(322-13*Math.sqrt(70))/900;
  const weights=[B,A,128/225,A,B];
  const truth=shellimage({...input.image,x_m,y_m:x_m,intervals:48,
    sphere:{...input.image.sphere,core_radius_nm:32}});
  return [0,Math.PI/2,Math.PI,3*Math.PI/2,Math.PI/4,5*Math.PI/4].map((phase_rad,k)=>{
    let flux=0;
    truth.field_sqrt_W_per_m.forEach((row,j)=>row.forEach(([[u,v],[p,q]],i)=>{
      const phase=phase_rad+2*Math.PI*50000*x_m[i];
      flux+=weights[i]*weights[j]*((u+3*Math.cos(phase))**2+
        (v+3*Math.sin(phase))**2+p*p+q*q);
    }));
    return {id:"f"+k,phase_rad,split:k<4?"fit":"holdout",power_W:1.03e-12*flux,sigma_W:5e-14};
  });
}
const input={"task":"shellphase","source":"synthetic camera","kind":"synthetic","image":{"source":"synthetic","na":0.8,"magnification":20,"irradiance_W_m2":1000000,"x_m":[-0.000001,-7.5e-7,-5e-7,-2.5e-7,0,2.5e-7,5e-7,7.5e-7,0.000001],"y_m":[-0.000001,-7.5e-7,-5e-7,-2.5e-7,0,2.5e-7,5e-7,7.5e-7,0.000001],"detector":{"shape":[1,1],"center_m":[0,0],"pitch_m":[0.000002,0.000002]},"sphere":{"wavelength_nm":532,"radius_nm":60,"core_n":[1.7,0.03],"shell_n":[1.3,0.01]}},"reference":{"source":"synthetic reference","frequency_per_m":[50000,0],"field_sqrt_W_per_m":[[3,0],[0,0]]},"core_radii_nm":[28,29,30,31,32,33,34,35,36],"gain_sigma":0.02};
const rows=synthesize(input);
const run=change=>shellphase({...input,observations:rows,...change});
const out=run({});
check(out.status==="grid_minimum"&&out.best_core_radius_nm===32);
check(out.fixed_gain_radius_nm===35&&out.holdout_count===2);
near(out.gain,1.03,.0003);
near(out.holdout_chi2,.057868,1e-4);

// Poison both unused frames. The entire fitted profile must remain unchanged.
const changed=run({observations:rows.map(r=>r.split==="fit"?r:{...r,power_W:0})});
check(JSON.stringify(out.profile)===JSON.stringify(changed.profile));
check(changed.holdout_chi2>1e5);
const missing=run({observations:rows.map((r,i)=>i===1||i===3?{...r,phase_rad:null}:r)});
check(missing.status==="phase_unresolved"&&missing.coverage.rank===2&&missing.excluded.length===2);
check(run({observations:rows.slice(0,4)}).status==="no_holdout");
const {image}=input;
check(run({image:{...image,na:.78}}).best_core_radius_nm===35);
const coarse=[-1e-6,0,1e-6];
const low=run({image:{...image,x_m:coarse,y_m:coarse}});
check(low.best_core_radius_nm===33&&low.holdout_chi2>10);
const same=run({image:{...image,sphere:{...image.sphere,core_n:image.sphere.shell_n}}});
check(same.status==="ambiguous"&&same.within_one_chi2_nm.length===9);
const partial=run({image:{...image,detector:{...image.detector,center_m:[1e-6,0]}}});
check(partial.status==="model_unresolved");
const dark=run({reference:{...input.reference,field_sqrt_W_per_m:[[0,0],[0,0]]}});
check(dark.status==="modulation_unresolved");
let rejected=false;
try { run({observations:[...rows,{...rows[0],split:"holdout"}]}) } catch { rejected=true }
check(rejected);

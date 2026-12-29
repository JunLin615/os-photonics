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

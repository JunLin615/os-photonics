const run = require("../os_photonics/cli.cjs");
const solve = req => JSON.parse(run(JSON.stringify(req))).result;
const base = {task:"stokes",wavelength_nm:600,angle_deg:0,substrate_n:1};
function near(x,y) {
  if (!(Math.abs(x-y)<1e-11)) throw Error(x+" differs from "+y);
}
const s = [2,0.3,-0.4,1.2];
const empty = solve({...base,stokes_W:s});
s.forEach((x,i)=>near(empty.transmitted_W[i],x));
const hwp = solve({...base,stokes_W:s,
  layers:[{axis:[1,1,0],n_o:1,n_e:2,thickness_nm:300}]});
[2,-0.3,-0.4,-1.2].forEach((x,i)=>near(hwp.transmitted_W[i],x));
const brew = solve({...base,angle_deg:Math.atan(1.5)*180/Math.PI,substrate_n:1.5,
                    stokes_W:[1,0,0,0]});
near(brew.reflected_W[0],0.5*(1.25/3.25)**2);
near(brew.reflected_W[1],-brew.reflected_W[0]);
near(brew.unaccounted_W,0);
const tir = solve({...base,incident_n:1.5,angle_deg:60,stokes_W:s});
near(tir.transmitted_W[0],0);
near(tir.reflected_W[0],2);

// Circular incidence. Verify V sign as well as signed U from the phase
// difference. Independent half-space Fresnel calculation below.
const pair = {...base,source:"synthetic",angle_deg:56,substrate_n:[3.7,.12],stokes_W:[1,0,0,1]};
for(const [n,k] of [[3.7,.12],[.8,.001]]){
  const beam=solve({...pair,substrate_n:[n,k]});
  const rad=56*Math.PI/180, c=Math.cos(rad), sx=Math.sin(rad);
  const d=n*n-k*k-sx*sx, h=Math.hypot(d,2*n*k);
  const u=Math.sqrt((h+d)/2), v=n*k/u;
  const amplitudes=[[1/c,u*(1+sx*sx/h),v*(1-sx*sx/h)],[c,u,v]].map(([a,b,f])=>{
    const m=(a+b)**2+f**2;
    return [(a*a-b*b-f*f)/m,-2*a*f/m,4*a*b/m];
  });
  const [[x,y,pt],[z,j,st]]=amplitudes;
  const expected=[1-(pt+st)/2,(st-pt)/2,x*j-y*z,x*z+y*j];
  expected.forEach((value,i)=>near(beam.reflected_W[i],value));
  near(beam.substrate_W,(pt+st)/2);
  near(beam.unaccounted_W,0);
  if(beam.evanescent_exit||beam.substrate_W<=0) throw Error("lossy load discarded");
}
const dispersive=solve({...pair,substrate_n:{source:"synthetic",samples:[[500,3.6,.1],[700,3.8,.14]]}});
near(dispersive.substrate_W,solve(pair).substrate_W);
const lossless=solve({...pair,substrate_n:{source:"synthetic",samples:[[500,.8,0],[700,.8,0]]}});
if(!lossless.evanescent_exit) throw Error("missed TIR");
near(lossless.transmitted_W[0],0);

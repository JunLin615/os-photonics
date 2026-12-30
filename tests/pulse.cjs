"use strict";
const pulse = require("../os_photonics/pulse.cjs");
function near(value, expected, tolerance=1e-12) {
  if (!(Math.abs(value-expected) <= tolerance)) throw Error(value+" != "+expected);
}
function fails(request) {
  try { pulse(request); } catch { return; }
  throw Error("accepted invalid pulse");
}

const stack = {substrate_n:1, polarization:"s", layers:[{n:1, thickness_nm:2997.92458}]};
const request = {stack, omega0_rad_fs:3, domega_rad_fs:Math.PI/20,
  amplitudes:Array.from({length:4}, () => [1e-8,0])};
const vacuum = pulse(request);
near(vacuum.incident.peak_time_fs,0);
near(vacuum.transmitted.peak_time_fs,10);
near(vacuum.transmitted.envelope[3][0],0.2*Math.cos(30));
near(vacuum.transmitted.envelope[3][1],0.2*Math.sin(30));
near(vacuum.transmitted.power_W_m[2],0);
near(vacuum.transmitted.energy_J_m/1e-16,4);
if (vacuum.reflected.peak_time_fs !== null) throw Error("dark reflection");

// 50 fs is indistinguishable from 10 fs in intensity on the 40 fs grid.
const wrapped = pulse({...request, stack:{...stack,layers:[{n:1,thickness_nm:14989.6229}]}});
near(wrapped.transmitted.peak_time_fs,10);
near(wrapped.transmitted.envelope[3][1],0.2*Math.sin(150));

// n=2 etalon. First transmitted amplitude 8/9, one return factor 1/9.
// Eight returns fit in a period and carrier phases recur after one period.
const etalon = pulse({...request, omega0_rad_fs:Math.PI, domega_rad_fs:Math.PI/80,
  amplitudes:Array.from({length:16}, () => [1e-8,0]),
  stack:{...stack,layers:[{n:2,thickness_nm:1498.96229}]}});
for (let j=0; j<8; j++) {
  const peak = etalon.transmitted.envelope[(9+2*j)%16];
  near(peak[0],0.4*(8/9)*(1/9)**j/(1-(1/9)**8));
  near(peak[1],0);
}

for (const polarization of ["s","p"]) {
  const amplitudes = [[2,1],[0,3],[1,0],[0,-1],[-1,2]];
  const out = pulse({...request,amplitudes,stack:{polarization,angle_deg:41,
    substrate_n:1.5,layers:[{n:[2,0.2],thickness_nm:124}]}});
  let energy = 0;
  for (const key of ["incident","reflected","transmitted"]) {
    const {spectrum,envelope} = out[key];
    const spectral = spectrum.reduce((s,[a,b]) => s+a*a+b*b,0);
    const temporal = envelope.reduce((s,[a,b]) => s+(a*a+b*b)*8e-15,0);
    near(temporal,spectral);
    if (key === "incident") near(temporal,21);
    else energy += temporal;
  }
  if (!(out.layer_J_m[0]>0)) throw Error("missing absorption");
  near(energy+out.layer_J_m[0],21);
}
fails({...request,omega0_rad_fs:0.1});
fails({...request,domega_rad_fs:0});
fails({...request,amplitudes:[[0,0],[0,0]]});
fails({...request,stack:{...stack,incident:[[1,0],[0,0]]}});
fails({...request,stack:{...stack,angle_deg:60,incident_n:2}});

{
  const q={"task":"pulse","stack":{"angle_deg":60,"substrate_n":1,"polarization":"s","layers":[{"n":1,"thickness_nm":2997.92458}]},"omega0_rad_fs":3,"domega_rad_fs":0.07853981633974483,"amplitudes":[[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0]],"gates_fs":[[17.5,22.5]],"fan":{"source":"synthetic","rays":[{"angle_deg":60,"weight":3},{"angle_deg":0,"weight":1}],"x_nm":5192.557689819587}};
  const a=pulse(q);
  const f=a.fan;
  near(a.transmitted.peak_time_fs,5);
  near(f.received.peak_time_fs,20);
  const E=a.incident.energy_J_m;
  near(f.received.energy_J_m/E,10/16);
  near(f.orthogonal_J_m/E,6/16);
  near(f.received.power_W_m[10]/f.received.power_W_m[12],1/9);
  // Independent rectangular exposure by midpoint integration of two
  // delayed finite combs. Retain each carrier phase.
  let gate=0;
  for(let i=0;i<2048;i++){
    const t=17.5+5*(i+.5)/2048;
    let x=0,y=0;
    for(const [delay,w] of [[20,.75],[10,.25]]){
      for(let k=-8;k<8;k++){
        const phase=3*delay+k*Math.PI/40*(delay-t);
        x+=w*Math.cos(phase);
        y+=w*Math.sin(phase);
      }
    }
    gate+=(x*x+y*y)/16/16/2048;
  }
  near(f.received.gates[0].energy_J_m/E,gate,3e-8);
  const lossy=pulse({...q,stack:{...q.stack,polarization:"p",
    layers:[{n:[1.5,.04],thickness_nm:300}]}}).fan;
  near(lossy.balance_error_J_m/E,0);
  near(lossy.projection_error_J_m/E,0);
  if(!(lossy.layer_J_m[0]>0))throw Error("expected layer heating");
  for(const rays of [[],[q.fan.rays[0],q.fan.rays[0]],[{angle_deg:60,weight:-1}]]){
    fails({...q,fan:{...q.fan,rays}});
  }
}

{
  const q={"task":"pulse","stack":{"substrate_n":1,"polarization":"s"},"omega0_rad_fs":3,"domega_rad_fs":0.07853981633974483,"amplitudes":[[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0]],"gates_fs":[[17.5,22.5]],"fan":{"source":"synthetic ±1","x_nm":250,"rays":[{"kx_rad_um":6.283185307179586,"weight":1},{"kx_rad_um":-6.283185307179586,"weight":1}]}};
  const fraction=r=>r.fan.received.energy_J_m/r.incident.energy_J_m;
  const dark=pulse(q);
  if(dark.fan.status!=="dark_or_unresolved")throw Error("unresolved null");
  near(fraction(dark),0,1e-28);
  const shifted=pulse({...q,fan:{...q.fan,x_nm:251}});
  near(fraction(shifted),Math.sin(2*Math.PI/1000)**2);
  const a=Math.asin(2*Math.PI*299.792458/3000)*180/Math.PI;
  const rays=[a,-a].map(angle_deg=>({angle_deg,weight:1}));
  const fixed=pulse({...q,fan:{...q.fan,rays}});
  let expected=0;
  for(let k=-8;k<8;k++)expected+=Math.sin(k*Math.PI**2/240)**2/16;
  near(fraction(fixed),expected);
  for(const bad of [[rays[0],q.fan.rays[0]],[{...rays[0],kx_rad_um:1}],
                    [{weight:1,kx_rad_um:9}]]){
    fails({...q,fan:{...q.fan,rays:bad}});
  }
}

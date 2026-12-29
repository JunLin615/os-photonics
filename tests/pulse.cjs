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

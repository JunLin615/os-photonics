"use strict";
const run = require("../os_photonics/cli.cjs");
const solve = request => JSON.parse(run(JSON.stringify(request))).result;
function near(x,y,tol=2e-12) {
  if (!(Math.abs(x-y)<tol)) throw new Error(x+" differs from "+y);
}

const base = {task:"film", wavelength_nm:600, substrate_n:1.5, polarization:"s"};
const glass = solve(base);
near(glass.r[0],-0.2);
near(glass.t[0],0.8);
near(glass.T,0.96);
near(Math.abs(glass.r_phase_rad),Math.PI);
near(solve({...base,polarization:"p",angle_deg:Math.atan(1.5)*180/Math.PI}).R,0);
const tir = solve({...base, incident_n:1.5, substrate_n:1, angle_deg:60});
near(tir.R,1);
near(tir.T,0);
const ar = solve({...base, layers:[{n:Math.sqrt(1.5),thickness_nm:150/Math.sqrt(1.5)}]});
near(ar.R,0);
near(ar.t_phase_rad,Math.PI/2);

for (const polarization of ["s","p"]) {
  const n = {source:"synthetic", samples:[[500,1.9,0.1],[700,2.1,0.3]]};
  const result = solve({...base, polarization, angle_deg:47,
    layers:[{n,thickness_nm:90},{n:1.8,thickness_nm:60}]});
  near(result.indices[1][1],0.2);
  near(result.balance_error,0);
  near(result.fields[1].A,0);
  // Semi-infinite absorber limit at normal incidence.
  const thick = solve({...base, polarization, layers:[{n,thickness_nm:1e7}]});
  near(thick.A,1-1.04/9.04);
  near(thick.T,0);
}

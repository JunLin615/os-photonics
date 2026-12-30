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

// Power subtraction rounds to zero long before this synthetic
// absorption can no longer be represented as a separate quantity.
const ports = require("../os_photonics/filmports.cjs");
for (const polarization of ["s","p"]) {
  const q={...base,polarization,substrate_n:1,layers:[{n:[1,1e-18],thickness_nm:600}]};
  near(solve(q).A/(4*Math.PI*1e-18),1,1e-12);
  // At a node, |E|² ≈ 4 k0² (z-d/2)². Absorbed power is cubic in d.
  const d=1e-4, k=1e-4, u=2*Math.PI*d/600;
  const pair=ports({...q,layers:[{n:[1,k],thickness_nm:d}],incident:[[1,0],[-1,0]]});
  near(pair.absorbed_W_m/(2*k*u**3/3),1,1e-9);
  // Independent Poynting-flux check inside a lossy evanescent layer.
  const film=solve({...q,incident_n:1.5,angle_deg:60,substrate_n:1.6,
    layers:[{n:[1,.02],thickness_nm:90},{n:[2,.04],thickness_nm:100}]});
  const field=film.fields[0], [x,y]=field.q, sx=1.5*Math.sin(Math.PI/3);
  const v=polarization==="p"?sx*sx/(x*x+y*y):0;
  const y0=polarization==="p"?3:.75;
  function flux([a,b],[c,d]){
    const hx=x*(1+v)*(a-c)-y*(1-v)*(b-d);
    const hy=y*(1-v)*(a-c)+x*(1+v)*(b-d);
    return ((a+c)*hx+(b+d)*hy)/y0;
  }
  near(field.A,flux(field.forward_left,field.backward_left)-
    flux(field.forward_right,field.backward_right));
}

// Exact grazing substrate: tangential-p vanishes but Ez does not.
for(const polarization of ["s","p"]) for(const sign of [-1,1]){
  const q={...base,polarization,incident_n:1.5,substrate_n:1,critical_exit:true,
    angle_deg:sign*Math.asin(2/3)*180/Math.PI};
  const r=solve(q),s=polarization==="s";
  near(r.r[0],s?1:-1);
  near(r.t[0],s?2:0);
  near(r.grazing.Ez[0],s?0:-sign*9/Math.sqrt(5));
  near(r.grazing.lateral_flux_ratio,sign*(s?8:18)/Math.sqrt(5));
  const coated={...q,layers:[{n:[1.25,.03],thickness_nm:104}]};
  const actual=solve(coated);
  near(actual.T,0);
  near(actual.R+actual.A,1);
  for(const side of [-1,1]){
    const gap=h=>{
      const {r}=solve({...coated,critical_exit:false,angle_deg:q.angle_deg+side*h});
      return Math.hypot(...r.map((x,i)=>x-actual.r[i]));
    };
    near(gap(1e-5)/gap(1e-7),10,.02);
  }
  for(const change of [{angle_deg:40},{substrate_n:[1,.001]},{transmission_sensitivity:true}]){
    let rejected=false;
    try{solve({...q,...change});}catch{rejected=true;}
    if(!rejected)throw Error("invalid grazing request");
  }
}

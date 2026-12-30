"use strict";

const add = ([a,b],[c,d]) => [a+c,b+d];
const sub = ([a,b],[c,d]) => [a-c,b-d];
const mul = ([a,b],[c,d]) => [a*c-b*d,a*d+b*c];
const scale = ([a,b],x) => [a*x,b*x];
const conj = ([a,b]) => [a,-b];
const layerLoss = require("./layerloss.cjs");
const norm = ([a,b]) => a*a+b*b;
const div = (x,y) => scale(mul(x,conj(y)),1/norm(y));
const one = [1,0];
const phase = z => norm(z)<1e-28 ? null : Math.atan2(z[1],z[0]);

function check(ok, message) {
  if (!ok) throw new RangeError(message);
}

const material = require("./materials.cjs").indexAt;

function film({wavelength_nm:w, angle_deg:angle=0, polarization:pol,
               incident_n:n0=1, substrate_n:ns, layers=[], critical_exit=false, transmission_sensitivity=false}) {
  check(Number.isFinite(w) && w>0 && Number.isFinite(angle) && Math.abs(angle)<90,
    "invalid wavelength or angle");
  check(pol==="s" || pol==="p", "polarization must be s or p");
  check(typeof transmission_sensitivity==="boolean","Expected a boolean sensitivity flag");
  const incident = material(n0,w);
  check(incident[1]===0, "incident medium must be lossless");
  let sx = incident[0]*Math.sin(angle*Math.PI/180);
  const media = [incident,...layers.map(l=>material(l.n,w)),material(ns,w)];
  check(typeof critical_exit==="boolean","expected boolean critical_exit");
  if (critical_exit) {
    check(!transmission_sensitivity,"no transmission sensitivity at critical exit");
    const [n,k]=media.at(-1);
    check(k===0 && n<incident[0] && Math.abs(Math.abs(sx)-n)<=8*Number.EPSILON*n,
      "critical_exit requires the critical angle of a transparent substrate");
    sx=angle<0?-n:n;
  }
  const modes = media.map((n,i) => {
    if (critical_exit && i===media.length-1) return {q:[0,0]};
    const eps = mul(n,n);
    const [a,b] = sub(eps,[sx*sx,0]);
    const h = Math.hypot(a,b);
    check(h>1e-14, "exact cutoff unsupported");
    // Outgoing square root without cancellation at small extinction.
    const re = Math.sqrt((h+Math.abs(a))/2);
    const q = a>=0 ? [re,b/(2*re)] : [b/(2*re),re];
    return {q, y:pol==="s" ? q : div(eps,q)};
  });
  const p = layers.map(({thickness_nm:d},i)=>{
    check(Number.isFinite(d) && d>=0, "invalid thickness_nm");
    const [u,v] = scale(modes[i+1].q,2*Math.PI*d/w);
    return scale([Math.cos(u),Math.sin(u)],Math.exp(-v));
  });
  // rho[i] looks into interface i from its left. The only propagation
  // factors used are forward traversals or decaying round trips.
  const count = layers.length;
  const fresnel = transmission_sensitivity?[]:null;
  const rho = [], enter = [], returns = [];
  for (let i=count;i>=0;--i) {
    const a = modes[i].y, b = modes[i+1].y;
    if(critical_exit && i===count){
      // Zero TE admittance or zero TM impedance at the final face.
      rho[i]=[pol==="s"?1:-1,0];
      enter[i]=[pol==="s"?2:0,0];
      returns[i]=[0,0];
      continue;
    }
    const r = div(sub(a,b),add(a,b));
    const back = i===count ? [0,0] : mul(mul(p[i],p[i]),rho[i+1]);
    const denom = add(one,mul(r,back));
    if(fresnel)fresnel[i]={r,denom};
    rho[i] = div(add(r,back),denom);
    enter[i] = div(scale(a,2),mul(add(a,b),denom));
    returns[i] = back;
  }

  let f = one;
  const fields = layers.map((layer,i)=>{
    const left = mul(f,enter[i]);
    const back = mul(left,returns[i]);
    f = mul(left,p[i]);
    const rightBack = mul(f,rho[i+1]);
    const kd = 2*Math.PI*layer.thickness_nm/w;
    return {forward_left:left, backward_left:back, forward_right:f,
      backward_right:rightBack, q:modes[i+1].q,
      A:layerLoss(media[i+1],modes[i+1].q,kd,left,rightBack,sx,pol)/modes[0].y[0]};
  });
  const r = rho[0], t = mul(f,enter[count]);
  const R = norm(r), T = critical_exit ? 0 : norm(t)*modes.at(-1).y[0]/modes[0].y[0];
  const A = fields.reduce((sum,l)=>sum+l.A,0);
  check([R,T,A].every(Number.isFinite), "ill-conditioned stack");
  const extra={};
  if (critical_exit) {
    // A vanishing tangential p field can coexist with a finite
    // longitudinal electric field. H is in vacuum impedance units.
    const hy=pol==="p"?scale(mul(f,modes[count].y),2):[0,0];
    const ez=scale(hy,-1/sx);
    check([...hy,...ez,...t].every(Number.isFinite),"unresolved grazing field");
    const lateral_flux_ratio=sx*(norm(t)+norm(ez))/modes[0].y[0];
    check(Number.isFinite(lateral_flux_ratio),"unresolved grazing flux");
    extra.grazing={kx_over_k0:sx,Ez:ez,Z0Hy:hy,lateral_flux_ratio};
  }
  if(fresnel){
    // Adjoint of log transmission with respect to the local return.
    // All complex derivatives are analytic before taking real power.
    let upstream=[0,0];
    extra.dlogt_per_nm=returns.slice(0,count).map((back,i)=>{
      const {r,denom}=fresnel[i];
      const local=div(sub(mul(upstream,sub(one,mul(r,r))),mul(r,denom)),mul(denom,denom));
      upstream=mul(local,mul(p[i],p[i]));
      const beta=scale(modes[i+1].q,2*Math.PI/w);
      const slope=mul([-beta[1],beta[0]],add(one,scale(mul(local,back),2)));
      check(slope.every(Number.isFinite),"unresolved transmission sensitivity");
      return slope;
    });
  }
  return {...extra,r,t,R,T,A,r_phase_rad:phase(r),t_phase_rad:phase(t),
    balance_error:1-R-T-A, fields, indices:media};
}

module.exports = film;

"use strict";

const film = require("./film.cjs");
const ports = require("./ports.cjs");
const sum = ([a,b],[c,d])=>[a+c,b+d];
const diff = ([a,b],[c,d])=>[a-c,b-d];
const mul = ([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const scale = ([a,b],s)=>[a*s,b*s];
const conj = ([a,b])=>[a,-b];
const degrees = 180/Math.PI;

module.exports = function filmports(input) {
  const {wavelength_nm,polarization,angle_deg=0,layers=[],
    incident=[[1,0],[0,0]]} = input;
  const left = film(input);
  const n0 = left.indices[0][0], [ns,k] = left.indices.at(-1);
  const sx = n0*Math.sin(angle_deg/degrees);
  if (k!==0 || Math.abs(sx)>=ns) throw Error("two lossless propagating ports required");
  const rear_angle_deg = degrees*Math.asin(sx/ns);
  const right = film({wavelength_nm,polarization,angle_deg:rear_angle_deg,
    incident_n:ns,substrate_n:n0,layers:layers.slice().reverse()});
  function exterior(n) {
    const q = Math.sqrt(n*n-sx*sx);
    return polarization==="s" ? q : n*n/q;
  }
  const y0 = exterior(n0), ys = exterior(ns);
  const S = [[left.r,scale(right.t,Math.sqrt(y0/ys))],
             [scale(left.t,Math.sqrt(ys/y0)),right.r]];
  const basis = "tangential-"+polarization;
  const response = ports({wavelength_nm,basis,sections:[{S,source:"film"}],incident});
  const a = scale(incident[0],1/Math.sqrt(y0)), b = scale(incident[1],1/Math.sqrt(ys));
  const layer_W_m = left.fields.map((front,i)=>{
    const back = right.fields.at(-1-i), q = front.q;
    // The backward problem references the opposite surface of each layer.
    // For p waves Y = epsilon/q = q + sx²/q.
    const y = polarization==="s" ? q : sum(q,scale(conj(q),sx*sx/mul(q,conj(q))[0]));
    function flux(side,opposite) {
      const plus = sum(mul(a,front["forward_"+side]),mul(b,back["backward_"+opposite]));
      const minus = sum(mul(a,front["backward_"+side]),mul(b,back["forward_"+opposite]));
      return mul(sum(plus,minus),conj(mul(y,diff(plus,minus))))[0];
    }
    return flux("left","right")-flux("right","left");
  });
  const absorbed_W_m = layer_W_m.reduce((s,p)=>s+p,0);
  return {basis,rear_angle_deg,kx_over_k0:sx,
    reference_planes_nm:[0,layers.reduce((s,l)=>s+l.thickness_nm,0)],
    S,incident,outgoing:response.outgoing,incident_W_m:response.incident_W_m,
    outgoing_W_m:response.outgoing_W_m,layer_W_m,absorbed_W_m,
    balance_error_W_m:response.missing_W_m-absorbed_W_m,
    reciprocal:response.reciprocal,passive:response.passive,
    reciprocity_error:response.reciprocity_error,max_power_gain:response.max_power_gain};
};

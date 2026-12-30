"use strict";
const oblique = require("./oblique.cjs");

const mul = ([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const add = ([a,b],[c,d])=>[a+c,b+d];
const conj = ([a,b])=>[a,-b];
const scale = ([a,b],s)=>[a*s,b*s];

function transform(jones,coherency) {
  function entry(i,j) {
    let z = [0,0];
    for (let a=0;a<2;a++) for (let b=0;b<2;b++)
      z = add(z,mul(mul(jones[i][a],coherency[a][b]),conj(jones[j][b])));
    return z;
  }
  const x = entry(0,0)[0], y = entry(1,1)[0], [u,v] = entry(0,1);
  return [x+y,x-y,2*u,2*v];
}

module.exports = function stokes(input) {
  const {incident_n:n=1,substrate_n:ns,angle_deg:angle=0,stokes_W:s} = input;
  if (!Array.isArray(s) || s.length!==4 || !s.every(Number.isFinite)
    || s[0]<=0 || Math.hypot(...s.slice(1))>s[0]*(1+1e-14))
    throw Error("invalid Stokes power vector");
  const model = oblique.direct(input);
  const {r,t,diagnostics,exit_index,exit_kind} = model;
  const absorbing = exit_kind==="absorbing_halfspace";
  const [I,Q,U,V] = s;
  const C = [[[(I+Q)/2,0],[U/2,V/2]],[[U/2,-V/2],[(I-Q)/2,0]]];
  const c = Math.cos(angle*Math.PI/180);
  const front = [n/c,n*c];
  const index = exit_index?.[0]??ns;
  const q2 = index*index-(n*Math.sin(angle*Math.PI/180))**2;
  const back = absorbing ? model.exit_flux_weights : q2>0 ? [index*index/Math.sqrt(q2),Math.sqrt(q2)] : [0,0];
  // Convert tangential fields to normal-power waves before applying J C J*.
  const normalize = (M,Y)=>M.map((row,i)=>row.map((z,j)=>scale(z,Math.sqrt(Y[i]/front[j]))));
  const reflected_W = transform(normalize(r,front),C);
  const transmitted_W = transform(normalize(t,back),C);
  return {reflected_W,transmitted_W,unaccounted_W:I-reflected_W[0]-transmitted_W[0],
          evanescent_exit:!absorbing&&q2<0,diagnostics,
          ...(exit_index?{exit_index,exit_kind}:{}),
          ...(absorbing?{substrate_W:transmitted_W[0],exit_q:model.exit_q}:{})};
};

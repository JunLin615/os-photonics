'use strict';

// Matrices operate on fixed laboratory x,y components of tangential E.
// The corresponding magnetic variable is Z0 (Hy, -Hx).
const plus = ([a,b],[c,d]) => [a+c,b+d];
const minus = ([a,b],[c,d]) => [a-c,b-d];
const scale = ([a,b],x) => [a*x,b*x];
const times = ([a,b],[c,d]) => [a*c-b*d,a*d+b*c];
const squared = ([a,b]) => a*a+b*b;
const matrix = f => [0,1].map(i => [0,1].map(j => f(i,j)));
const add = (a,b) => matrix((i,j) => plus(a[i][j],b[i][j]));
const sub = (a,b) => matrix((i,j) => minus(a[i][j],b[i][j]));
const mul = (a,b) => matrix((i,j) =>
  plus(times(a[i][0],b[0][j]),times(a[i][1],b[1][j])));
const iso = n => matrix((i,j) => i===j ? n : [0,0]);
const I = iso([1,0]);

function inverse([[a,b],[c,d]]) {
  const det = minus(times(a,d),times(b,c));
  const weight = squared(det);
  if (!(weight > 0 && Number.isFinite(weight))) throw Error('unresolved interface inverse');
  const factor = [det[0]/weight,-det[1]/weight];
  const adj = [[d,scale(b,-1)],[scale(c,-1),a]];
  return matrix((i,j) => times(factor,adj[i][j]));
}

function index(n) {
  const z = typeof n === 'number' ? [n,0] : n;
  if (!Array.isArray(z) || z.length !== 2 || !z.every(Number.isFinite)
      || !(z[0] > 0 && z[1] >= 0)) throw Error('expected passive index n>0, k>=0');
  return z;
}

function layer({n_u,n_v,axis_deg,thickness_nm}, wavelength) {
  if (!Number.isFinite(axis_deg) || !Number.isFinite(thickness_nm) || thickness_nm < 0)
    throw Error('finite axis_deg and nonnegative thickness_nm required');
  const theta = (axis_deg % 180) * Math.PI/180;
  const c = Math.cos(theta), s = Math.sin(theta);
  const rotate = (a,b) => {
    const cross = scale(minus(a,b),s*c);
    return [[plus(scale(a,c*c),scale(b,s*s)),cross],
            [cross,plus(scale(a,s*s),scale(b,c*c))]];
  };
  const phase = ([n,k]) => {
    const d = 2*Math.PI*thickness_nm/wavelength;
    return scale([Math.cos(n*d),Math.sin(n*d)],Math.exp(-k*d));
  };
  const u = index(n_u), v = index(n_v);
  return {Y:rotate(u,v), P:rotate(phase(u),phase(v))};
}

// Real normal flux for each incident column, relative to unit incidence.
function flux(f,b,Y,n) {
  const e = add(f,b), h = mul(Y,sub(f,b));
  return [0,1].map(j => [0,1].reduce((sum,i) =>
    sum+e[i][j][0]*h[i][j][0]+e[i][j][1]*h[i][j][1],0)/n);
}

module.exports = function anisotropic({wavelength_nm:w, incident_n=1, substrate_n,
                                       layers=[], angle_deg=0}) {
  if (angle_deg !== 0) throw Error('only normal incidence supported');
  if (!Number.isFinite(w) || w <= 0 || !Array.isArray(layers))
    throw Error('positive wavelength_nm and layer array required');
  const [n,k] = index(incident_n);
  if (k !== 0) throw Error('incident medium must be lossless');
  const exit = index(substrate_n);
  const media = [{Y:iso([n,0])}, ...layers.map(l => layer(l,w)), {Y:iso(exit),P:I}];
  const enter = [], back = [], rho = [];
  rho[layers.length+1] = iso([0,0]);
  for (let i=layers.length; i>=0; i--) {
    const left = media[i].Y, {Y:right,P} = media[i+1];
    // B maps outgoing to returning waves on the right of the interface.
    // Continuity gives [left (I+B) + right (I-B)] F = 2 left.
    // Matrix order matters when adjacent principal axes differ.
    const B = mul(P,mul(rho[i+1],P));
    const system = add(mul(left,add(I,B)),mul(right,sub(I,B)));
    const F = mul(inverse(system),add(left,left));
    rho[i] = sub(mul(add(I,B),F),I);
    enter[i] = F;
    back[i] = B;
  }
  let f = I;
  const layer_A = layers.map((_,i) => {
    const {Y,P} = media[i+1];
    const start = mul(enter[i],f);
    f = mul(P,start);
    const first = flux(start,mul(back[i],start),Y,n);
    const last = flux(f,mul(rho[i+1],f),Y,n);
    return first.map((v,j) => v-last[j]);
  });
  const r = rho[0], t = mul(enter[layers.length],f);
  const power = (m,ratio) => [0,1].map(j => ratio*(squared(m[0][j])+squared(m[1][j])));
  const R = power(r,1), T = power(t,exit[0]/n);
  const A = [0,1].map(j => layer_A.reduce((sum,row) => sum+row[j],0));
  const balance_error = A.map((a,j) => 1-R[j]-T[j]-a);
  if (![...balance_error,...layer_A.flat()].every(Number.isFinite))
    throw Error('unresolved stack');
  return {r,t,R,T,A,layer_A,balance_error};
};

'use strict';

const Z = [0,0], O = [1,0];
const add = ([a,b],[c,d]) => [a+c,b+d];
const sub = ([a,b],[c,d]) => [a-c,b-d];
const times = ([a,b],[c,d]) => [a*c-b*d,a*d+b*c];
const scale = ([a,b],s) => [a*s,b*s];
const abs = z => Math.hypot(...z);
const positive = x => Number.isFinite(x) && x>0;
function reciprocal([a,b]) {
  const n = a*a+b*b;
  if (!positive(n)) throw Error('unresolved division');
  return [a/n,-b/n];
}

const array = (n,fn) => Array.from({length:n},(_,i)=>fn(i));
const matrix = (m,n,fn) => array(m,i=>array(n,j=>fn(i,j)));
const identity = n => matrix(n,n,(i,j)=>i===j?O:Z);
const map = (A,f) => A.map((row,i)=>row.map((z,j)=>f(z,i,j)));
const sum = (A,B) => map(A,(z,i,j)=>add(z,B[i][j]));
const mul = (A,B) => matrix(A.length,B[0].length,(i,j)=>
  A[i].reduce((total,z,k)=>add(total,times(z,B[k][j])),Z));
const norm = A => Math.max(...A.map(row=>row.reduce((s,z)=>s+abs(z),0)));

function shortExp(B) {
  let term=identity(4), out=term;
  for (let j=1;j<=16;j++) {
    term=map(mul(term,B),z=>scale(z,1/j));
    out=sum(out,term);
  }
  return out;
}

function epsilon(n) {
  const z = typeof n==='number' ? [n,0] : n;
  if (!Array.isArray(z) || z.length!==2 || !positive(z[0]) ||
      !Number.isFinite(z[1]) || z[1]<0) throw Error('expected passive layer index');
  return times(z,z);
}

function generator({axis,n_o,n_e,thickness_nm:d},s,w) {
  if (!Array.isArray(axis) || axis.length!==3 || !axis.every(Number.isFinite) ||
      !positive(Math.hypot(...axis))) throw Error('nonzero finite [x,y,z] axis required');
  if (!Number.isFinite(d) || d<0) throw Error('invalid thickness_nm');
  const a=axis.map(v=>v/Math.hypot(...axis));
  const ordinary=epsilon(n_o), delta=sub(epsilon(n_e),ordinary);
  const e=matrix(3,3,(i,j)=>add(i===j?ordinary:Z,scale(delta,a[i]*a[j])));

  // State [Ex, Ey, Z0 Hy, -Z0 Hx]. Eliminate Ez by Dz/eps0 = -s Z0 Hy.
  const inv=reciprocal(e[2][2]);
  const ez=[e[2][0],e[2][1],[s,0],Z].map(z=>times(z,scale(inv,-1)));
  const dielectric = i => ez.map((z,j)=>add(j<2?e[i][j]:Z,times(e[i][2],z)));
  const D=[
    ez.map((z,j)=>add(j===2?O:Z,scale(z,s))),
    [Z,Z,Z,O],
    dielectric(0),
    dielectric(1).map((z,j)=>j===1?sub(z,[s*s,0]):z)
  ];
  return map(D,z=>times(z,[0,2*Math.PI*d/w]));
}

function admittance(n,s) {
  const q2=n*n-s*s;
  if (!Number.isFinite(q2) || Math.abs(q2)<1e-14*n*n) throw Error('unresolved port cutoff');
  const q=q2>0?[Math.sqrt(q2),0]:[0,Math.sqrt(-q2)];
  return [[scale(reciprocal(q),n*n),Z],[Z,q]];
}

function condition(A,inverse) {
  const k=norm(A)*norm(inverse);
  if (!(k<=1e10)) throw Error('ill-conditioned transfer or boundary solve');
  return k;
}

const I=identity(2);
const minus=(A,B)=>map(A,(z,i,j)=>sub(z,B[i][j]));
function inverse2([[a,b],[c,d]]) {
  const detInv=reciprocal(sub(times(a,d),times(b,c)));
  return map([[d,scale(b,-1)],[scale(c,-1),a]],z=>times(z,detInv));
}

// Virtual ports share a real admittance Y, so each artificial interface
// cancels. Propagate the full tangential state only across a short step.
function scattering(G,Y,diag) {
  const count=Math.max(0,Math.ceil(Math.log2(2*norm(G))));
  if (!(count<=32)) throw Error('unresolved phase scale');
  diag.layer_doublings.push(count);
  const step=map(G,z=>scale(z,2**(-count)));
  const F=shortExp(step);
  const back=shortExp(map(step,z=>scale(z,-1)));
  diag.max_transfer_condition=Math.max(diag.max_transfer_condition,condition(F,back));

  const invY=inverse2(Y);
  const W=matrix(4,4,(i,j)=>i<2?I[i][j%2]:scale(Y[i-2][j%2],j<2?1:-1));
  const V=matrix(4,4,(i,j)=>j<2?scale(I[i%2][j],0.5):scale(invY[i%2][j-2],i<2?0.5:-0.5));
  const M=mul(V,mul(F,W));  // [right+, right-] = M [left+, left-]
  const block=(p,q)=>matrix(2,2,(i,j)=>M[i+p][j+q]);
  const A=block(0,0), B=block(0,2), C=block(2,0), D=block(2,2);
  let tb=inverse2(D);
  diag.max_feedback_condition=Math.max(diag.max_feedback_condition,condition(D,tb));
  let r=map(mul(tb,C),z=>scale(z,-1)), rb=mul(B,tb), t=sum(A,mul(B,r));
  for (let j=0;j<count;j++) {
    // Join identical two-ports. P and Q map left and right illumination
    // respectively to the forward wave at their common interface.
    const H=feedback(rb,r,diag);
    const P=mul(H,t), Q=mul(H,mul(rb,tb));
    const nextR=sum(r,mul(tb,mul(r,P)));
    const nextTb=mul(tb,sum(tb,mul(r,Q)));
    rb=sum(rb,mul(t,Q));
    t=mul(t,P);
    r=nextR;
    tb=nextTb;
  }
  return {r,rb,t,tb};
}

function feedback(rb,r,diag) {
  const M=minus(I,mul(rb,r)), H=inverse2(M);
  diag.max_feedback_condition=Math.max(diag.max_feedback_condition,condition(M,H));
  return H;
}

function flux(state,incident) {
  return array(2,j=>[0,1].reduce((p,i)=>{
    const [a,b]=state[i][j], [c,d]=state[i+2][j];
    return p+a*c+b*d;
  },0)/incident[j][j][0]);
}

module.exports = function oblique({wavelength_nm:w, angle_deg:angle=0, incident_n:n=1,
                                   substrate_n:ns, layers=[]}) {
  if (![w,n,ns].every(positive) || !Number.isFinite(angle) || Math.abs(angle)>=90 ||
      !Array.isArray(layers)) throw Error('positive wavelength, real positive ports and |angle| < 90 required');
  const s=n*Math.sin(angle*Math.PI/180);
  const incident=admittance(n,s), exit=admittance(ns,s);
  const end=sum(incident,exit), inverse=inverse2(end);
  const diagnostics={max_transfer_condition:1,boundary_condition:condition(end,inverse),
    max_feedback_condition:1,layer_doublings:[]};
  const ports=layers.map(layer=>scattering(generator(layer,s,w),incident,diagnostics));
  const rho=Array(layers.length+1), through=Array(layers.length);
  rho[layers.length]=mul(inverse,minus(incident,exit));
  // Load each layer with the reflection from everything to its right.
  for (let i=layers.length-1;i>=0;i--) {
    const L=ports[i], load=rho[i+1];
    through[i]=mul(feedback(L.rb,load,diagnostics),L.t);
    rho[i]=sum(L.r,mul(L.tb,mul(load,through[i])));
  }
  const r=rho[0], R=flux([...r,...mul(incident,r)],incident);
  let f=I;
  const power=[flux([...sum(I,r),...mul(incident,minus(I,r))],incident)];
  for (let i=0;i<layers.length;i++) {
    f=mul(through[i],f);
    const b=mul(rho[i+1],f);
    power.push(flux([...sum(f,b),...mul(incident,minus(f,b))],incident));
  }
  const t=mul(mul(inverse,sum(incident,incident)),f);
  const T=flux([...t,...mul(exit,t)],incident);
  const layer_A=layers.map((_,i)=>power[i].map((p,j)=>p-power[i+1][j]));
  const absorbed=array(2,j=>layer_A.reduce((v,row)=>v+row[j],0));
  const balance_error=R.map((v,j)=>1-v-T[j]-absorbed[j]);
  if (![...balance_error,...T,...R,...t.flat(2),...r.flat(2)].every(Number.isFinite))
    throw Error('unresolved response');
  return {r,t,R,T,A:absorbed,layer_A,balance_error,diagnostics};
};

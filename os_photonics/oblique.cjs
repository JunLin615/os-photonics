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

function exp4(A) {
  // Scale to norm <= 1/2 before summing the matrix exponential.
  const count = Math.max(0,Math.ceil(Math.log2(2*norm(A))));
  if (!(count<=32)) throw Error('unresolved phase scale');
  const B = map(A,z=>scale(z,2**(-count)));
  let term=identity(4), out=term;
  for (let j=1;j<=16;j++) {
    term=map(mul(term,B),z=>scale(z,1/j));
    out=sum(out,term);
  }
  for (let j=0;j<count;j++) out=mul(out,out);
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
  const states=Array(layers.length+1);
  states[layers.length]=[...identity(2),...exit];
  let reverse=identity(4), forward=identity(4), maxCondition=1;
  for (let i=layers.length-1;i>=0;i--) {
    const G=generator(layers[i],s,w);
    const back=exp4(map(G,z=>scale(z,-1))), ahead=exp4(G);
    reverse=mul(back,reverse);
    forward=mul(forward,ahead);
    maxCondition=Math.max(maxCondition,condition(back,ahead),condition(reverse,forward));
    states[i]=mul(back,states[i+1]);
  }

  // At the entrance A t = I+r and B t = Y0 (I-r).
  const A=states[0].slice(0,2), B=states[0].slice(2);
  const system=sum(mul(incident,A),B);
  const [[a,b],[c,d]]=system;
  const detInv=reciprocal(sub(times(a,d),times(b,c)));
  const inverse=map([[d,scale(b,-1)],[scale(c,-1),a]],z=>times(z,detInv));
  const boundaryCondition=condition(system,inverse);
  const t=mul(inverse,sum(incident,incident));
  const r=map(mul(A,t),(z,i,j)=>i===j?sub(z,O):z);
  const R=flux([...r,...mul(incident,r)],incident);
  const power=states.map(state=>flux(mul(state,t),incident));
  const T=power.at(-1);
  const layer_A=layers.map((_,i)=>power[i].map((p,j)=>p-power[i+1][j]));
  const absorbed=array(2,j=>layer_A.reduce((v,row)=>v+row[j],0));
  const balance_error=R.map((v,j)=>1-v-T[j]-absorbed[j]);
  if (![...balance_error,...T,...R,...t.flat(2),...r.flat(2)].every(Number.isFinite))
    throw Error('unresolved response');
  return {r,t,R,T,A:absorbed,layer_A,balance_error,
    diagnostics:{max_transfer_condition:maxCondition,boundary_condition:boundaryCondition}};
};

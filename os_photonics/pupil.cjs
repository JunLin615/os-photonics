'use strict';

const film = require('./film.cjs');
const tau=2*Math.PI, Z0=376.730313;
const add=([a,b],[c,d])=>[a+c,b+d];
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const scale=([a,b],v)=>[a*v,b*v];
const norm=([a,b])=>a*a+b*b;
const inv=([a,b])=>scale([a,-b],1/(a*a+b*b));
const mix=(x,a,y,b)=>add(scale(x,a),scale(y,b));
const array=(n,fn)=>Array.from({length:n},(_,i)=>fn(i));
const grid=(h,w,fn)=>array(h,j=>array(w,i=>fn(j,i)));

function check(field,h,w) {
  if (!Array.isArray(field) || field.length!==h) throw Error('invalid grid height');
  for (const row of field) {
    if (!Array.isArray(row) || row.length!==w) throw Error('invalid grid width');
    for (const z of row) {
      if (!Array.isArray(z) || z.length!==2 || !Number.isFinite(z[0]) || !Number.isFinite(z[1]))
        throw Error('expected finite complex samples');
    }
  }
}

function transform(field,inverse=false) {
  const h=field.length, w=field[0].length;
  const basis=n=>grid(n,n,(j,i)=>{
    const t=(inverse?tau:-tau)*((i*j)%n)/n;
    return [Math.cos(t),Math.sin(t)];
  });
  const X=basis(w), Y=basis(h);
  const dot=(row,at)=>row.reduce((s,z,i)=>add(s,mul(z,at(i))),[0,0]);
  const rows=grid(h,w,(j,i)=>dot(X[i],l=>field[j][l]));
  return grid(h,w,(j,i)=>scale(dot(Y[j],l=>rows[l][i]),inverse?1:1/(w*h)));
}

function output(bins,h,w) {
  const component=l=>{
    const field=transform(grid(h,w,(j,i)=>bins[j][i][l]),true);
    check(field,h,w);
    return field;
  };
  return {ex:component(0),ey:component(1),ez:component(2)};
}

// Outgoing kz/k0 in a passive exit medium, including evanescence.
function longitudinal(n,r) {
  const [a,b]=add(mul(n,n),[-r*r,0]);
  const m=Math.sqrt((Math.hypot(a,b)+Math.abs(a))/2);
  return a>=0?[m,b/(2*m)]:[b/(2*m),m];
}

module.exports = function pupil({ex,ey,dx_nm:dx,dy_nm:dy,wavelength_nm:wavelength,
                                 incident_n=1,substrate_n,layers=[],angle_deg,polarization}) {
  if (angle_deg!==undefined || polarization!==undefined)
    throw Error('angle and polarization are determined by the incident field');
  if (![dx,dy].every(v=>Number.isFinite(v)&&v>0)) throw Error('expected positive pitches');
  const h=ex?.length,w=ex?.[0]?.length;
  if (!(h>0 && w>0 && h<=64 && w<=64)) throw Error('expected 1..64 samples per axis');
  check(ex,h,w);
  check(ey,h,w);
  const stack={wavelength_nm:wavelength,incident_n,substrate_n,layers};
  const {indices}=film({...stack,polarization:'s'});
  const n=indices[0][0], ns=indices.at(-1);
  const X=transform(ex), Y=transform(ey);
  const total=[X,Y].reduce((s,g)=>g.flat().reduce((v,z)=>v+norm(z),s),0);
  if (!(total>0 && Number.isFinite(total))) throw Error('nonzero finite incident field required');
  const empty=()=>[[0,0],[0,0],[0,0]];
  const reflected=grid(h,w,empty), transmitted=grid(h,w,empty);
  const loss=layers.map(()=>0);
  let incoming=0, returned=0, outgoing=0, dropped=0, nyquist=0, maxAngle=0;
  const order=(j,count)=>2*j<count?j:j-count;
  const cache=new Map();
  for (let j=0;j<h;j++) for (let i=0;i<w;i++) {
    const x=X[j][i], y=Y[j][i], energy=norm(x)+norm(y);
    // Avoid treating DFT roundoff as illumination at a singular cutoff.
    if (energy<=1e-26*total) { dropped+=energy; continue; }
    const kx=order(i,w)*wavelength/(w*dx), ky=order(j,h)*wavelength/(h*dy);
    const r=Math.hypot(kx,ky);
    if (!(r<n)) throw Error('grazing or evanescent incident bin');
    const u=r?kx/r:1, v=r?ky/r:0;
    const p=mix(x,u,y,v), s=mix(x,-v,y,u);
    const q=Math.sqrt((n-r)*(n+r));
    const wp=norm(p)*n*n/q, ws=norm(s)*q;
    incoming+=wp+ws;
    if (2*i===w || 2*j===h) nyquist+=wp+ws;

    if (!cache.has(r)) {
      const angle_deg=Math.asin(r/n)*360/tau;
      const solve=polarization=>film({...stack,angle_deg,polarization});
      cache.set(r,{P:solve('p'),S:solve('s'),angle_deg});
    }
    const {P,S,angle_deg}=cache.get(r);
    maxAngle=Math.max(maxAngle,angle_deg);
    const pr=mul(p,P.r), sr=mul(s,S.r), pt=mul(p,P.t), st=mul(s,S.t);
    const exit=longitudinal(ns,r);
    // Tangential p is unchanged as a basis vector on reflection. Ez
    // reverses its sign relative to p because the reflected kz is negative.
    reflected[j][i]=[mix(pr,u,sr,-v),mix(pr,v,sr,u),scale(pr,r/q)];
    transmitted[j][i]=[mix(pt,u,st,-v),mix(pt,v,st,u),scale(mul(pt,inv(exit)),-r)];
    returned+=norm(pr)*n*n/q+norm(sr)*q;
    outgoing+=norm(pt)*mul(mul(ns,ns),inv(exit))[0]+norm(st)*exit[0];
    loss.forEach((_,l)=>{ loss[l]+=wp*P.fields[l].A+ws*S.fields[l].A; });
  }
  const R=returned/incoming, T=outgoing/incoming, layer_A=loss.map(a=>a/incoming);
  const A=layer_A.reduce((s,a)=>s+a,0);
  const input_power_w=incoming/(2*Z0)*(w*dx*1e-9)*(h*dy*1e-9);
  if (![R,T,A,input_power_w].every(Number.isFinite) || input_power_w<=0)
    throw Error('unresolved normal power');
  return {reflected:output(reflected,h,w),transmitted:output(transmitted,h,w),
    input_power_w,R,T,A,layer_A,balance_error:1-R-T-A,
    diagnostics:{max_angle_deg:maxAngle,nyquist_power_fraction:nyquist/incoming,
      dropped_transverse_fraction:dropped/total,distinct_angles:cache.size}};
};

'use strict';
const portgauge=require('../os_photonics/portgauge.cjs');
const b={wavelength_nm:1000,channels:['L','R'],reference_planes_nm:[0,1000]};
const z=[0,0],o=[1,0],i=[0,1];
const input={reference:{...b,source:'synthetic through',S:[[z,o],[o,z]]},
  target:{...b,source:'synthetic shifted',S:[[z,i],[i,z]]}};
const r=portgauge(input);

const check=ok=>{if (!ok) throw Error('unexpected phase consistency');};
const near=(a,b,t=1e-9)=>{if (!(Math.abs(a-b)<=t)) throw Error(a+' vs '+b);};
const p=t=>[Math.cos(t),Math.sin(t)];
const times=([x,y],[a,b])=>[x*a-y*b,x*b+y*a];
const mag=z=>Math.hypot(...z);
const shift=(S,t)=>S.map((row,j)=>row.map((v,k)=>times(v,p(t[j]+t[k]))));
const q=(A,B,extra={})=>{
  const common={wavelength_nm:1550,channels:A.map((_,j)=>'p'+j),reference_planes_nm:A.map(()=>0)};
  return portgauge({reference:{...common,source:'synthetic reference',S:A},
    target:{...common,source:'synthetic observation',S:B,...extra}});
};
check(r.status==='compatible'&&r.components[0].freedom==='continuous');
check(!r.phase_product_identifiable[0][0]&&r.phase_product_identifiable[0][1]);
near(r.max_residual,0);

// Symmetric complex Hadamard family. All entries have magnitude 1/2
// and all columns are orthonormal. First row and self-loop force
// every phase product to one, so the interior phase cannot change.
function had(t) {
  const u=p(t),v=u.map(x=>-x),m=[-1,0];
  return [[o,o,o,o],[o,u,m,v],[o,m,o,m],[o,v,m,u]].map(row=>row.map(a=>a.map(x=>x/2)));
}
const A=had(0),B=had(0.37);
for (const S of [A,B]) for (let j=0;j<4;j++) for (let k=0;k<4;k++) {
  near(mag(S[j][k]),0.5);
  const terms=S.map(row=>times([row[j][0],-row[j][1]],row[k]));
  near(terms.reduce((s,v)=>s+v[0],0),Number(j===k));
  near(terms.reduce((s,v)=>s+v[1],0),0);
  near(S[j][k][1],S[k][j][1]);
}
const incompatible=q(A,B);
check(incompatible.status==='incompatible'&&incompatible.reason==='phase_closure');
const moved=q(B,shift(B,[3.1,-2.9,0.5,-1.75]));
check(moved.status==='compatible'&&moved.phase_product_identifiable.flat().every(Boolean));
near(moved.max_residual,0);

// Odd cycles fix twice the root phase without any observed reflection.
// Independent components retain separate sign choices.
const odd=[[z,o,o],[o,z,i],[o,i,z]];
const tri=q(odd,shift(odd,[-3,1.9,3.07]));
check(tri.components[0].freedom==='common_sign'&&tri.phase_product_identifiable[0][0]);
const disconnected=q([[o,z],[z,i]],[[i,z],[z,o]]);
check(!disconnected.phase_product_identifiable[0][1]&&disconnected.components.length===2);

// Opposite directions must have the same phase product. The nominal
// phases straddle the wrap. A compromise is feasible, but forcing
// the first tree edge to its nominal phase would reject it.
const C=[[z,p(Math.PI-0.04)],[p(-Math.PI+0.04),z]];
const compromise=q(input.reference.S,C,{absolute_error:0.05});
check(compromise.status==='compatible'&&compromise.branches>0);
check(compromise.max_residual<=0.050000001);
check(q(input.reference.S,C,{absolute_error:0.03}).reason==='phase_closure');
check(q(input.reference.S,C,{absolute_error_bounds:[[0,0.02],[0.07,0]]}).status==='compatible');
check(q([[o]],[[[0.9,0]]],{absolute_error:0.01}).reason==='magnitude');
check(q([[o]],[[z]],{absolute_error:1}).components[0].freedom==='continuous');
for (const bad of [{channels:['R','L']},{wavelength_nm:1},{absolute_error:-1},
    {reference_planes_nm:[0]},{S:[[1]]},{absolute_error_bounds:[[0]]}]) {
  let failed=false;
  try {portgauge({...input,target:{...input.target,...bad}});} catch {failed=true;}
  check(failed);
}

const h=[0.5,0];
const budget=portgauge({reference:{...input.reference,S:[[h,h],[h,h]]},
  target:{...input.target,S:[[h,times(h,p(0.04))],[h,h]],absolute_error:0.015},max_branches:1});
check(budget.status==='unresolved'&&budget.reason==='branch_limit');
check(incompatible.first_conflict!==null);

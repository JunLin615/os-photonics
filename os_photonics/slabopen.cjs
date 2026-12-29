'use strict';

const aslab=require('./aslab.cjs');
const guidebox=require('./guidebox.cjs');
const array=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const positive=v=>Number.isFinite(v) && v>0;
const add=([a,b],[c,d])=>[a+c,b+d];
const sub=([a,b],[c,d])=>[a-c,b-d];
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const scale=([a,b],s)=>[s*a,s*b];
const abs=z=>Math.hypot(...z);
const power=([a,b])=>a*a+b*b;
const phase=t=>[Math.cos(t),Math.sin(t)];
const sum=v=>v.reduce(add,[0,0]);

function solve(A,b) {
  const rows=A.map((r,i)=>r.concat([b[i]]));
  const n=b.length, size=Math.max(...A.flat().map(abs));
  for (let k=0;k<n;k++) {
    let p=k;
    for (let j=k+1;j<n;j++) if (abs(rows[j][k])>abs(rows[p][k])) p=j;
    [rows[k],rows[p]]=[rows[p],rows[k]];
    const [x,y]=rows[k][k], d=x*x+y*y;
    if (!(Math.sqrt(d)>64*Number.EPSILON*n*size)) throw new RangeError('unresolved defect matrix');
    const inv=[x/d,-y/d];
    for (let j=k+1;j<=n;j++) rows[k][j]=mul(rows[k][j],inv);
    for (let i=0;i<n;i++) if (i!==k) {
      const f=rows[i][k];
      for (let j=k+1;j<=n;j++) rows[i][j]=sub(rows[i][j],mul(f,rows[k][j]));
    }
  }
  const field=rows.map(row=>row[n]);
  const residual=Math.max(...A.map((row,i)=>abs(sub(sum(row.map((z,j)=>mul(z,field[j]))),b[i]))));
  return {field,residual};
}

// Reflection-even subspace: combine mirrored samples with sqrt(2)
// weights, preserving Euclidean norm and the center (if present).
function lattice(spec,M,L,N,pair=null) {
  const {wavelength_nm,n_core:n,n_clad:c,n_defect:b,thickness_nm,length_nm,tolerance}=spec;
  const h=thickness_nm/M,d=length_nm/L,k=2*Math.PI/wavelength_nm;
  const a=(d/h)**2,K=(k*d*c)**2,V=(k*d)**2*(n*n-c*c);
  const m=Math.ceil(M/2), cut=2*Math.asin(k*h*c/2);
  const shift=(k*d)**2*(b*b-n*n);
  function regular(lambda) {
    const cos=1-(K+V-lambda)/(2*a);
    const u=[1,M%2?cos:2*cos-1];
    for (let i=2;i<=m;i++) u.push(2*cos*u[i-1]-u[i-2]);
    return {edge:u[m-1],next:u[m],values:array(m,i=>u[i]*(i===0 && M%2?1:Math.SQRT2))};
  }
  // Match the last pair to the one-sided decaying exterior recurrence.
  function state(eta) {
    const lambda=K+4*a*Math.sinh(eta/2)**2;
    const {edge,next,values}=regular(lambda);
    return {lambda,values,edge,residual:next-edge*Math.exp(-eta)};
  }
  let lo=0,hi=2*Math.asinh(Math.sqrt(V/(4*a)));
  if (!(state(lo).residual<0 && state(hi).residual>0))
    throw new RangeError('unbracketed discrete bound mode');
  for (let i=0;i<70;i++) {
    const mid=(lo+hi)/2;
    if (state(mid).residual>0) hi=mid;
    else lo=mid;
  }
  const {lambda,values,edge}=state(hi);
  const norm=Math.sqrt(values.reduce((s,x)=>s+x*x,0)+2*edge**2/Math.expm1(2*hi));
  const f=values.map(x=>x/norm);
  const theta=2*Math.asin(Math.sqrt(lambda)/2), G=1/(2*Math.sin(theta));
  // Optional pair keeps only the perturbed rows as unknowns. The gap
  // is an undisturbed slab and enters the discrete Green function exactly.
  const gapCells=pair?.gap ?? 0;
  const position=j=>j+(pair && j>=L/2?gapCells:0);
  const spanCells=L+gapCells;
  const input=array(m*L,i=>scale(phase(position(Math.floor(i/m))*theta),f[i%m]));
  function integrate(panels) {
    const continuum=[];
    const closure=array(m,i=>array(m,j=>f[i]*f[j]));
    const kernel=array(spanCells,l=>array(m,i=>array(m,j=>mul([0,-G*f[i]*f[j]],phase(theta*l)))));
    // Accumulate the propagating block separately for the counterfactual
    // with evanescent inter-segment coupling suppressed.
    let propagating=null;
    for (const open of [true,false]) {
      if (!open && pair?.omit_evanescent)
        propagating=kernel.map(a=>a.map(row=>row.map(z=>z.slice())));
      const span=open?cut:Math.PI-cut;
      for (let j=0;j<=panels;j++) {
        const u=j/panels,dt=(open?-1:1)*span*u*u,t=cut+dt;
        const v=-4*a*Math.sin(cut+dt/2)*Math.sin(dt/2);
        const r=regular(v);
        // Normalize the exterior cosine/sine combination to unit amplitude.
        const s=Math.sin(t);
        const factor=(j===panels) ? 0 :
          s/Math.hypot(s*r.edge,r.next-Math.cos(t)*r.edge);
        const profile=r.values.map(x=>x*factor);
        const weight=(j===0 || j===panels ? 1 : j%2 ? 4 : 2)/(3*panels*Math.PI);
        const q=weight*(j===0 ? Math.sqrt(span/(2*a*Math.sin(cut))) :
          2*span*u/Math.sqrt(Math.abs(v)*(4-v)));
        const angle=open?2*Math.asin(Math.sqrt(Math.abs(v))/2):0;
        const gamma=open?phase(angle):[1/(1-v/2+Math.sqrt(-v*(4-v))/2),0];
        if (open) continuum.push({angle,q,profile});
        let z=open?[0,-q]:[-q,0];
        for (let l=0;l<spanCells;l++) {
          for (let x=0;x<m;x++) for (let y=0;y<m;y++) {
            const w=profile[x]*profile[y];
            const entry=kernel[l][x][y];
            entry[0]+=z[0]*w;
            entry[1]+=z[1]*w;
            if (!l) closure[x][y]+=2*span*u*weight*w;
          }
          z=mul(z,gamma);
        }
      }
    }
    const closure_error=Math.max(...closure.flatMap((row,i)=>row.map((x,j)=>Math.abs(x-Number(i===j)))));
    const A=array(m*L,i=>array(m*L,j=>{
      const x=Math.floor(i/m),y=Math.floor(j/m);
      const l=Math.abs(position(x)-position(y));
      const data=propagating && (x<L/2)!==(y<L/2) ? propagating : kernel;
      return add([Number(i===j),0],scale(data[l][i%m][j%m],shift));
    }));
    const {field,residual}=solve(A,input);
    const drive=field.map(z=>scale(z,-shift));
    function project(p,t,left) {
      let z=[0,0];
      for (let l=0;l<L;l++) {
        let x=0,y=0;
        for (let j=0;j<m;j++) {
          x+=drive[l*m+j][0]*p[j];
          y+=drive[l*m+j][1]*p[j];
        }
        z=add(z,mul([x,y],phase((left?position(l):spanCells-1-position(l))*t)));
      }
      return z;
    }
    // Shift both axial reference planes half a cell out to the physical faces.
    const r=mul(phase(theta),mul([0,-G],project(f,theta,true)));
    const t=mul(phase(theta),add(phase((spanCells-1)*theta),mul([0,-G],project(f,theta,false))));
    const flux=left=>G*continuum.reduce((s,b)=>s+b.q*power(project(b.profile,b.angle,left)),0);
    const radiation_left=flux(true),radiation_right=flux(false);
    const R=power(r),T=power(t),radiation=radiation_left+radiation_right;
    return {r,t,R,T,radiation_left,radiation_right,radiation,closure_error,
      balance_error:1-R-T-radiation,defect_residual:residual};
  }
  const fine=integrate(N),coarse=integrate(N/2);
  const change=difference(fine,coarse);
  const error=Math.max(change.r_error,change.t_error,Math.abs(change.radiation_delta),
    fine.closure_error,Math.abs(fine.balance_error),fine.defect_residual);
  if (!Number.isFinite(error)) throw new RangeError('unresolved spectral integral');
  return {status:error<=tolerance?'resolved':'unresolved',spacing_nm:h,dz_nm:d,
    core_cells:M,length_cells:L,phase_step_rad:theta,transverse_n_eff:Math.sqrt(lambda)/(k*d),
    longitudinal_n_eff:theta/(k*d),quadrature_change:change,...fine};
}

function difference(a,b) {
  return {r_error:abs(sub(a.r,b.r)),t_error:abs(sub(a.t,b.t)),R_delta:a.R-b.R,T_delta:a.T-b.T,
    radiation_delta:a.radiation-b.radiation};
}

module.exports=function slabopen(input) {
  const {wavelength_nm,n_core:n,n_clad:c,n_defect:b,thickness_nm:H,length_nm:D,
    core_cells:M,length_cells:L,panels=256,tolerance=1e-6,padding_cells:pads=[3,6,10]}=input;
  if (![wavelength_nm,n,c,b,H,D,tolerance].every(positive) || n<=c ||
      !Number.isInteger(M) || !Number.isInteger(L) || M<1 || L<1 || M>12 || L>16 || M*L>48 ||
      !Number.isInteger(panels) || panels<16 || panels>2048 || panels%4 ||
      !Array.isArray(pads) || !pads.every(p=>Number.isInteger(p) && p>0 && 2*p+M<=40) ||
      new Set(pads).size!==pads.length) throw new RangeError('invalid TE slab, mesh, padding or quadrature');
  const k=2*Math.PI/wavelength_nm;
  if (!(k*H*Math.sqrt(n*n-c*c)<2.8 && k*H*c/M<2 && k*D*Math.max(n,b)/L<2))
    throw new RangeError('require narrow single-mode guide and resolved lattice branches');
  const spec={...input,tolerance};
  const base=lattice(spec,M,L,panels), mesh=lattice(spec,2*M,2*L,panels);
  const exact=aslab({wavelength_nm,n_core:n,n_bottom:c,n_top:c,thickness_nm:H,polarization:'TE'});
  if (!exact.modes.length) throw new RangeError('unresolved reference slab mode');
  const analytic_n_eff=exact.modes[0].n_eff;
  const resolved=base.status==='resolved' && mesh.status==='resolved';
  const boxes=pads.map(p=>{
    const row=v=>array(2*p+M,i=>i>=p && i<p+M?v:c);
    const index_grid=[row(n),...array(L,()=>row(b)),row(n)];
    let box;
    try {
      box=guidebox({wavelength_nm,spacing_nm:H/M,dz_nm:D/L,polarization:'TE',index_grid});
    } catch(e) {
      if (!(e instanceof RangeError)) throw e;
      return {padding_cells:p,status:'box_unresolved',reason:e.message};
    }
    const guided=box.basis.map((m,i)=>m.kind==='guided'?i:-1).filter(i=>i>=0);
    if (guided.length!==2) return {padding_cells:p,status:'box_basis_change'};
    const [i,j]=guided;
    const shift=phase(-box.basis[i].phase_step_rad);
    const r=mul(shift,box.S[i][i]),t=mul(shift,box.S[j][i]);
    const value={r,t,R:power(r),T:power(t),radiation:box.summaries[i].box_radiation};
    return {status:'computed',padding_cells:p,unitarity_error:box.unitarity_error,...value,
      comparison:base.status==='resolved'?difference(value,base):null};
  });
  return {method:'symmetric-even-open-TE',status:resolved?'resolved':'unresolved',
    wavelength_nm,thickness_nm:H,length_nm:D,n_core:n,n_clad:c,n_defect:b,panels,tolerance,
    reference_planes_nm:[0,D],analytic_n_eff,base,mesh,comparison:resolved?difference(mesh,base):null,boxes};
};

// Internal companion for slabcircuit after validating the single segment.
// Use the same physical segment and gap at either mesh resolution.
module.exports.pair=function pair(single,multiplier,gapCells,omitEvanescent) {
  const M=single.base.core_cells*multiplier;
  const L=single.base.length_cells*multiplier;
  return lattice({...single,length_nm:2*single.length_nm},M,2*L,single.panels,
    {gap:multiplier*gapCells,omit_evanescent:omitEvanescent});
};

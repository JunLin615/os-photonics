'use strict';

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

module.exports=function guideopen(input) {
  const {wavelength_nm,spacing_nm:h,dz_nm:d,n_core:n,n_clad:c,defect_indices:g,
    padding_cells:pads=[3,6,10,18],panels=512,tolerance=1e-7}=input;
  if (![wavelength_nm,h,d,n,c,tolerance].every(positive) || n<=c ||
      !Array.isArray(g) || !g.length || g.length>32 || !g.every(positive) ||
      !Array.isArray(pads) || !pads.every(p=>Number.isInteger(p) && p>=1 && p<=19) ||
      new Set(pads).size!==pads.length || !Number.isInteger(panels) ||
      panels<16 || panels>4096 || panels%4)
    throw new RangeError('need positive real TE guide, 1..32 changed cells and valid padding and panels');
  const k=2*Math.PI/wavelength_nm, kd=k*d, a=(d/h)**2, K=(kd*c)**2;
  const V=kd*kd*(n-c)*(n+c), gap=Math.hypot(2*a,V);
  const weight=V/gap, lambda=K+V*V/(gap+2*a);
  if (!(k*h*c<2 && kd*Math.max(n,...g)<2 && lambda>0 && lambda<4 && weight>0))
    throw new RangeError('refine grid to resolve the propagating branch and transverse continuum');
  const theta=2*Math.asin(Math.sqrt(lambda)/2), cut=2*Math.asin(k*h*c/2);
  const G=weight/(2*Math.sin(theta)), L=g.length;
  const defect=g.map(x=>kd*kd*(x-n)*(x+n));
  const guided=array(L,j=>mul([0,-G],phase(j*theta)));

  function integrate(N) {
    const kernel=guided.map(z=>z.slice());
    const propagating=[];
    let mass=0;
    // Continuum local spectral measure of a single-site transverse guide.
    // The change t=cut +/- span*u² removes the axial grazing singularity.
    for (const open of [true,false]) {
      const span=open?cut:Math.PI-cut;
      for (let j=0;j<=N;j++) {
        const u=j/N;
        const dt=(open?-1:1)*span*u*u, t=cut+dt;
        const b=-4*a*Math.sin(cut+dt/2)*Math.sin(dt/2);
        const s=2*a*Math.sin(t);
        const density=(s/Math.hypot(V,s))**2/Math.PI;
        const quad=(j===0 || j===N ? 1 : j%2 ? 4 : 2)/(3*N);
        mass+=quad*density*2*span*u;
        const q=quad*density*(j===0 ? Math.sqrt(span/(2*a*Math.sin(cut))) :
          2*span*u/Math.sqrt(Math.abs(b)*(4-b)));
        const angle=open ? 2*Math.asin(Math.sqrt(Math.abs(b))/2) : 0;
        const gamma=open ? phase(angle) : [1/(1-b/2+Math.sqrt(-b*(4-b))/2),0];
        let v=open ? [0,-q] : [-q,0];
        for (let l=0;l<L;l++) {
          kernel[l]=add(kernel[l],v);
          v=mul(v,gamma);
        }
        if (open) propagating.push({angle,q});
      }
    }
    // Self-consistent Lippmann-Schwinger equation only on changed cells.
    const A=array(L,i=>array(L,j=>add([Number(i===j),0],scale(kernel[Math.abs(i-j)],defect[j]))));
    const {field,residual}=solve(A,array(L,j=>phase(j*theta)));
    const drives=field.map((v,j)=>scale(v,-defect[j]));
    const amplitude=(angle,left)=>sum(drives.map((z,j)=>mul(z,phase(angle*(left?j:L-1-j)))));
    const r=mul([0,-G],amplitude(theta,true));
    const t=add(phase(theta*(L-1)),mul([0,-G],amplitude(theta,false)));
    // Direct continuum flux; do not infer it by closing the power budget.
    const flux=left=>G*propagating.reduce((v,m)=>v+m.q*power(amplitude(m.angle,left)),0);
    const radiation_left=flux(true),radiation_right=flux(false);
    const R=power(r),T=power(t),radiation=radiation_left+radiation_right;
    return {r,t,R,T,radiation,radiation_left,radiation_right,balance_error:1-R-T-radiation,
      continuum_weight:mass,weight_error:mass+weight-1,defect_residual:residual};
  }
  const fine=integrate(panels),coarse=integrate(panels/2);
  const convergence={panels,tolerance,r_delta:abs(sub(fine.r,coarse.r)),t_delta:abs(sub(fine.t,coarse.t)),
    radiation_delta:Math.abs(fine.radiation-coarse.radiation)};
  const error=Math.max(convergence.r_delta,convergence.t_delta,convergence.radiation_delta,
    Math.abs(fine.weight_error),Math.abs(fine.balance_error),fine.defect_residual);
  if (!Number.isFinite(error)) throw new RangeError('unresolved spectral integral');
  const status=error<=tolerance?'resolved':'unresolved';
  const boxes=pads.map(p=>{
    const row=v=>array(2*p+1,i=>i===p?v:c);
    const index_grid=[n,...g,n].map(row);
    let box;
    try {box=guidebox({wavelength_nm,polarization:'TE',spacing_nm:h,dz_nm:d,index_grid});}
    catch(e) {
      if (!(e instanceof RangeError)) throw e;
      return {padding_cells:p,status:'box_unresolved',reason:e.message};
    }
    const i=box.basis.findIndex(m=>m.side==='left' && m.kind==='guided');
    const j=box.basis.findIndex(m=>m.side==='right' && m.kind==='guided');
    if (i<0 || j<0) return {padding_cells:p,status:'no_bound_candidate'};
    const remove=phase(-2*box.basis[i].phase_step_rad);
    const r=mul(box.S[i][i],remove), t=mul(box.S[j][i],remove);
    const radiation=box.summaries[i].box_radiation;
    return {padding_cells:p,status:'computed',r,t,R:power(r),T:power(t),radiation,
      channels_per_side:box.basis.length/2,unitarity_error:box.unitarity_error,
      comparison:status==='resolved'?{r_error:abs(sub(r,fine.r)),t_error:abs(sub(t,fine.t)),
        radiation_delta:radiation-fine.radiation}:null};
  });
  return {method:'infinite-transverse-lattice-TE',status,wavelength_nm,spacing_nm:h,dz_nm:d,
    n_core:n,n_clad:c,defect_indices:g,reference_planes_nm:[0,(L-1)*d],guided_weight:weight,
    phase_step_rad:theta,continuum_cut_rad:cut,...fine,convergence,boxes};
};

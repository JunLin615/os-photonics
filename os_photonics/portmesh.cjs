'use strict';
const vectorlaunch=require('./vectorlaunch.cjs');
const positive=x=>Number.isFinite(x)&&x>0;
const pair=z=>Array.isArray(z)&&z.length===2&&z.every(Number.isFinite);
const array=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const grid=(nx,ny)=>array(ny,()=>array(nx,()=>[0,0]));
const sub=([x,y],[u,v])=>[x-u,y-v];
const accumulate=(z,x,w)=>{z[0]+=w*x[0];z[1]+=w*x[1];};
const dot=([x,y],[a,b])=>x*a+y*b;

// Intersect source and target dual cells on integer coordinates
// 0..2*s*t. Half-width boundary cells occur on the nodal axis.
function fragments(s,t,nodal) {
  const axis=(i,n,m)=>nodal?
    [Math.max(0,2*i-1)*m,Math.min(2*n,2*i+1)*m]:[2*i*m,(2*i+2)*m];
  const out=[];
  let i=0,j=0;
  while (i<s+Number(nodal)&&j<t+Number(nodal)) {
    const [a,b]=axis(i,s,t),[c,d]=axis(j,t,s);
    const length=Math.min(b,d)-Math.max(a,c);
    out.push({i,j,span:length/(2*s),fraction:length/(d-c)});
    if (b<=d) i++;
    if (d<=b) j++;
  }
  return out;
}

function moments() {
  const sums={net_W:0,E2_V2:0,H2_A2:0};
  function add(e,h,w) {
    sums.net_W+=dot(e,h)*w/2;
    sums.E2_V2+=dot(e,e)*w;
    sums.H2_A2+=dot(h,h)*w;
  }
  function result() {
    const flux_bound_W=Math.sqrt(sums.E2_V2)*Math.sqrt(sums.H2_A2)/2;
    if (![...Object.values(sums),flux_bound_W].every(Number.isFinite))
      throw new RangeError('unresolved transverse field norms');
    return {...sums,flux_bound_W};
  }
  return {add,result};
}

module.exports=function portmesh(input) {
  const {fields:f,field_spacing_nm:h,spacing_nm:d,index_grid:g}=input;
  const sx=f?.Ex_V_m?.[0]?.length,sy=f?.Ey_V_m?.length,nx=g?.[0]?.length,ny=g?.length;
  if (![h,d].every(positive)||!positive((d*1e-9)**2)||
      ![sx,sy,nx,ny].every(x=>Number.isInteger(x)&&x>0)||
      sx*sy>65536||nx>12||ny>12||input.focus!==undefined)
    throw new RangeError('need two pitches, transverse fields and a vectorchannel index grid');
  if (Math.abs(h/d*sx/nx-1)>1e-12||Math.abs(h/d*sy/ny-1)>1e-12)
    throw new RangeError('the registered physical rectangles must coincide');
  const fields={},original=moments(),mapped=moments(),lost=moments();
  for (const x of [true,false]) {
    const ek=x?'Ex_V_m':'Ey_V_m',hk=x?'Hy_A_m':'Hx_A_m';
    const rows=sy+Number(x),cols=sx+Number(!x);
    for (const a of [f[ek],f[hk]]) {
      if (!Array.isArray(a)||a.length!==rows||!a.every(row=>Array.isArray(row)&&
          row.length===cols&&row.every(pair))) throw new RangeError('invalid edge family '+ek+' / '+hk);
    }
    const E=fields[ek]=grid(nx+Number(!x),ny+Number(x));
    const H=fields[hk]=grid(nx+Number(!x),ny+Number(x));
    const X=fragments(sx,nx,!x),Y=fragments(sy,ny,x);
    for (const v of Y) for (const u of X) {
      const weight=u.fraction*v.fraction;
      accumulate(E[v.j][u.j],f[ek][v.i][u.i],weight);
      accumulate(H[v.j][u.j],f[hk][v.i][u.i],weight);
    }
    // Calculate the missing joint E,H moment on the overlay itself.
    // Subtracting two nearly equal total fluxes would lose precision.
    for (const v of Y) for (const u of X) {
      const e=f[ek][v.i][u.i],b=f[hk][v.i][u.i],em=E[v.j][u.j],bm=H[v.j][u.j];
      const area=u.span*v.span*(d*1e-9)**2;
      const orient=z=>x?z:[-z[0],-z[1]];
      original.add(e,orient(b),area);
      mapped.add(em,orient(bm),area);
      lost.add(sub(e,em),orient(sub(b,bm)),area);
    }
  }
  const before=original.result(),after=mapped.result(),residual=lost.result();
  const launch=vectorlaunch({...input,fields});
  const fraction=k=>before[k]?residual[k]/before[k]:null;
  const balance=before.net_W-residual.net_W-launch.input_net_W;
  const total=launch.status==='projected'?
    before.net_W-residual.net_W-launch.projected_net_W-launch.residual_net_W:null;
  if (![balance,total??0].every(Number.isFinite)) throw new RangeError('unresolved mesh balance');
  return {method:'staggered-dual-cell-projection',source:launch.source,
    wavelength_nm:launch.wavelength_nm,z_nm:launch.z_nm,spacing_nm:d,field_spacing_nm:h,
    source_cells:[sx,sy],target_cells:[nx,ny],fields,before,after,residual,
    unresolved_E_fraction:fraction('E2_V2'),unresolved_H_fraction:fraction('H2_A2'),
    mesh_balance_error_W:balance,total_balance_error_W:total,launch};
};

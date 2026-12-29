'use strict';
const Z=376.730313668;
const positive=x=>Number.isFinite(x)&&x>0;
const label=s=>typeof s==='string'&&s.trim().length>0;
const pair=z=>Array.isArray(z)&&z.length===2&&z.every(Number.isFinite);
const mul=([a,b],[c,d])=>[a*c-b*d,b*c+a*d];
const conj=([a,b])=>[a,-b];
const mag=z=>Math.hypot(...z);
const plus=([a,b],[c,d])=>[a+c,b+d];
const scale=([a,b],s)=>[a*s,b*s];
const dot=(a,b)=>a.reduce((z,x,k)=>plus(z,mul(conj(x),b[k])),[0,0]);

function signature(m) {
  const {fields:f,n_eff:n,n_eff_error:d,relative_error:e}=m;
  if (!positive(n)||!Number.isFinite(d)||d<0||!Number.isFinite(e)||e<0||e>=1)
    throw new RangeError('need n_eff, absolute n_eff_error and relative_error in [0,1)');
  const ny=f?.Ey_V_m?.length,nx=f?.Ex_V_m?.[0]?.length;
  if (!(nx>=1&&ny>=1&&nx*ny<=16384)) throw new RangeError('need transverse edge fields');
  function flat(a,h,w) {
    if (!Array.isArray(a)||a.length!==h||
        !a.every(r=>Array.isArray(r)&&r.length===w&&r.every(pair)))
      throw new RangeError('misaligned transverse edge samples');
    return a.flat();
  }
  const E=flat(f.Ex_V_m,ny+1,nx).concat(flat(f.Ey_V_m,ny,nx+1));
  const H=flat(f.Hy_A_m,ny+1,nx).concat(flat(f.Hx_A_m,ny,nx+1).map(z=>scale(z,-1)));
  const x=E.concat(H.map(z=>scale(z,Z)));
  const norm=Math.sqrt(dot(x,x)[0]);
  if (!positive(norm)) throw new RangeError('unresolved transverse norm');
  return {nx,ny,E,H,v:x.map(z=>scale(z,1/norm)),n,d,e};
}

function basis(b) {
  const {modes,channels,port_ids,reference_planes_nm:planes,spacing_nm:h}=b;
  if (!positive(h)||!positive(b.wavelength_nm)||!label(b.source)||
      !Array.isArray(modes)||!modes.length||modes.length>8||
      ![channels,port_ids,planes].every(a=>Array.isArray(a)&&a.length===modes.length)||
      !channels.every(label)||new Set(channels).size!==channels.length||
      !port_ids.every(label)||!planes.every(Number.isFinite))
    throw new RangeError('need sourced 1..8 channel labels, port_ids and reference planes');
  const rows=modes.map(signature);
  let power_error=0;
  for (const [i,a] of rows.entries()) {
    a.group=port_ids[i];a.plane=planes[i];a.clustered=false;
    for (const [j,c] of rows.entries()) if (port_ids[j]===a.group) {
      if (a.nx!==c.nx||a.ny!==c.ny||planes[j]!==a.plane)
        throw new RangeError('need one grid and plane per port');
      if (j!==i&&Math.abs(a.n-c.n)<=a.d+c.d+1e-12*Math.max(a.n,c.n)) a.clustered=true;
      const g=scale(plus(dot(a.E,c.H),dot(a.H,c.E)),(h*1e-9)**2/4);
      power_error=Math.max(power_error,Math.hypot(g[0]-(i===j?1:0),g[1]));
    }
  }
  if (!(power_error<=1e-6)) throw new RangeError('expected orthogonal unit-power incident waves');
  return {rows,power_error};
}

// A norm ball of radius e ||v|| subtends angle asin(e). The triangle
// inequality for complex rays gives squared shape-overlap intervals.
function compare(a,b) {
  if (a.group!==b.group) return null;
  if (a.plane!==b.plane||a.nx!==b.nx||a.ny!==b.ny)
    throw new RangeError('incompatible port planes or grids');
  const z=dot(a.v,b.v),r=mag(z),angle=Math.acos(Math.min(1,r));
  const span=Math.asin(a.e)+Math.asin(b.e),err=a.e+b.e+a.e*b.e;
  const min=angle+span>=Math.PI/2?0:Math.cos(angle+span)**2;
  const max=Math.cos(Math.max(0,angle-span))**2;
  return {nominal:Math.min(1,r*r),min,max,
    align:r>err?scale(conj(z),1/r):null,phase_error_rad:r>err?Math.asin(err/r):null};
}

module.exports=function porttrack({reference:A,target:B,error_source,min_overlap=0.8}) {
  if (!label(error_source)||!Number.isFinite(min_overlap)||min_overlap<0||min_overlap>1)
    throw new RangeError('need error_source and min_overlap in [0,1]');
  const a=basis(A),b=basis(B),n=a.rows.length;
  if (a.rows.length!==b.rows.length||A.spacing_nm!==B.spacing_nm)
    throw new RangeError('unequal count or pitch');
  const S=B.S;
  if (S!==undefined&&(!Array.isArray(S)||S.length!==n||
      !S.every(r=>Array.isArray(r)&&r.length===n&&r.every(pair))))
    throw new RangeError('need a square complex target S');
  const overlaps=a.rows.map(u=>b.rows.map(v=>compare(u,v)));
  const choices=[];
  function visit(order,score) {
    if (order.length===n) choices.push({order,score});
    else overlaps[order.length].forEach((edge,k)=>{
      if (edge&&!order.includes(k)) visit([...order,k],score+edge.nominal);
    });
  }
  visit([],0);
  if (!choices.length) throw new RangeError('port membership changed');
  const best=choices.reduce((x,y)=>y.score>x.score?y:x);
  const matches=best.order.map((k,i)=>{
    let gap=null;
    for (const rival of choices) if (rival.order[i]!==k) {
      // Terms shared by the assignments cancel exactly.
      const delta=rival.order.reduce((s,j,l)=>j===best.order[l]?s:
        s+overlaps[l][best.order[l]].min-overlaps[l][j].max,0);
      if (gap===null||gap>delta) gap=delta;
    }
    const m=overlaps[i][k];
    const status=a.rows[i].clustered||b.rows[k].clustered?'index_cluster':
      gap!==null&&gap<=1e-12?'assignment_unresolved':
      m.min<min_overlap?'overlap_unresolved':!m.align?'phase_unresolved':'matched';
    return {reference:A.channels[i],target:B.channels[k],target_index:k,status,
      margin_lower:gap,...m};
  });
  const ok=matches.every(m=>m.status==='matched');
  const describe=({rows})=>rows.map(({n,d,e,nx,ny})=>({
    n_eff:n,n_eff_error:d,relative_error:e,nx,ny}));
  const out={method:'bounded-port-shape-assignment',status:ok?'matched':'unresolved',
    source:B.source,reference_source:A.source,error_source,wavelength_nm:B.wavelength_nm,
    reference_wavelength_nm:A.wavelength_nm,reference_planes_nm:A.reference_planes_nm,
    channels:A.channels,port_ids:A.port_ids,target_channels:B.channels,spacing_nm:A.spacing_nm,
    min_overlap,matches,overlaps,reference_bounds:describe(a),target_bounds:describe(b),
    power_gram_error:[a.power_error,b.power_error],S:null};
  if (ok&&S) {
    // Incoming basis multiplied by u, outgoing by u* under time reversal.
    out.S=matches.map(x=>matches.map(y=>mul(mul(x.align,y.align),S[x.target_index][y.target_index])));
    out.phase_only_error=matches.map((x,i)=>matches.map((y,j)=>
      2*mag(out.S[i][j])*Math.sin((x.phase_error_rad+y.phase_error_rad)/2)));
    if (!out.S.flat().every(pair)||!out.phase_only_error.flat().every(Number.isFinite))
      throw new RangeError('unresolved aligned matrix');
  }
  return out;
};

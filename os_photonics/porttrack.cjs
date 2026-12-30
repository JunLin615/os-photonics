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

// Hold the physical launch fixed in the reference basis. For D S D
// the output D cancels in a sum of orthogonal detected powers. The
// same input phase must be used in every row and every pair term.
function coherentPower(request,out) {
  const {channels,S,matches}=out,n=channels.length;
  const {source,incident,receive_channels=channels,max_boxes=256}=request??{};
  if (!label(source)||!Array.isArray(incident)||incident.length!==n||!incident.every(pair)||
      !Array.isArray(receive_channels)||!receive_channels.length||
      new Set(receive_channels).size!==receive_channels.length||
      !receive_channels.every(k=>channels.includes(k))||
      !Number.isInteger(max_boxes)||max_boxes<1||max_boxes>2048)
    throw new RangeError('need sourced incident waves, distinct receiver labels and 1..2048 boxes');
  const incident_W=incident.reduce((s,z)=>s+mag(z)**2,0);
  const {tolerance_W=1e-7*incident_W}=request;
  if (!positive(incident_W)||!positive(tolerance_W)) throw new RangeError('invalid coherent power or tolerance');
  const info={source,incident,incident_W,receive_channels,tolerance_W,max_boxes};
  if (!S) return {...info,status:'unresolved_alignment',interval_W:null};
  const rows=receive_channels.map(name=>S[channels.indexOf(name)].map((z,i)=>mul(z,incident[i])));
  const limits=matches.map(m=>m.phase_error_rad);
  const zero=limits.map(()=>0),phase=x=>[Math.cos(x),Math.sin(x)];
  const power=theta=>rows.reduce((sum,row)=>sum+
    mag(row.reduce((z,a,i)=>plus(z,mul(a,phase(theta[i]))),[0,0]))**2,0);
  const nominal_W=power(zero);
  const diag=rows.reduce((s,r)=>s+r.reduce((t,z)=>t+mag(z)**2,0),0);
  const pairs=[],influence=zero.slice();
  for (let i=0;i<n;i++) for (let j=i+1;j<n;j++) {
    const c=rows.reduce((s,r)=>plus(s,mul(conj(r[i]),r[j])),[0,0]);
    const a=2*mag(c);
    if (!a) continue;
    pairs.push({i,j,a,phi:Math.atan2(c[1],c[0])});
    influence[i]+=a;influence[j]+=a;
  }
  if (![diag,nominal_W,...influence].every(Number.isFinite)) throw new RangeError('nonfinite power products');
  let minimum={power_W:nominal_W,phase_rad:zero},maximum=minimum;
  function probe(theta) {
    const v={power_W:power(theta),phase_rad:theta};
    if (!Number.isFinite(v.power_W)) throw new RangeError('unresolved coherent power');
    if (v.power_W<minimum.power_W) minimum=v;
    if (v.power_W>maximum.power_W) maximum=v;
  }
  // With one nonzero cross term, extrema occur at endpoints or
  // stationary points of a single cosine over a relative phase arc.
  if (pairs.length===1) {
    const {i,j,phi}=pairs[0],r=limits[i]+limits[j];
    if (r>0) for (const d of [-r,r,-phi,Math.PI-phi,-Math.PI-phi]) {
      if (Math.abs(d)>r) continue;
      const theta=zero.slice();
      theta[i]=-limits[i]*(d/r);theta[j]=limits[j]*(d/r);
      probe(theta);
    }
  }
  if (pairs.length<=1) return {...info,status:'analytic',nominal_W,minimum,maximum,
    interval_W:[minimum.power_W,maximum.power_W],gap_W:0,boxes:0};

  function box(mid,r) {
    probe(mid);
    let lo=diag,hi=diag,rem=0;
    const grad=zero.slice();
    for (const {i,j,a,phi} of pairs) {
      const t=phi+mid[j]-mid[i],w=r[i]+r[j];
      const dist=Math.acos(Math.cos(t));
      lo+=a*Math.cos(Math.min(Math.PI,dist+w));
      hi+=a*Math.cos(Math.max(0,dist-w));
      const g=a*Math.sin(t);
      grad[i]+=g;grad[j]-=g;
      rem+=a*w*w/2;
    }
    // The linearized terms share each phase. Bound the quadratic
    // remainder by the global second derivative bound of each cosine.
    const u=grad.map((g,i)=>Math.sign(g)*r[i]);
    probe(mid.map((x,i)=>x+u[i]));probe(mid.map((x,i)=>x-u[i]));
    const v=power(mid),spread=rem+grad.reduce((s,g,i)=>s+Math.abs(g)*r[i],0);
    return {mid,r,lo:Math.max(0,lo,v-spread),hi:Math.min(hi,v+spread)};
  }
  const boxes=[box(zero,limits)];
  for (;;) {
    let k=0,lo=minimum.power_W,hi=maximum.power_W,gap=0;
    boxes.forEach((b,i)=>{
      lo=Math.min(lo,b.lo);hi=Math.max(hi,b.hi);
      const g=Math.max(minimum.power_W-b.lo,b.hi-maximum.power_W);
      if (g>gap) {k=i;gap=g;}
    });
    if (!Number.isFinite(lo+hi)) throw new RangeError('unresolved coherent interval');
    if (gap<=tolerance_W||boxes.length>=max_boxes)
      return {...info,status:gap<=tolerance_W?'bounded':'budget_limit',nominal_W,
        minimum,maximum,interval_W:[lo,hi],gap_W:gap,boxes:boxes.length};
    const {mid,r}=boxes[k];
    const scores=r.map((v,i)=>v*influence[i]),j=scores.indexOf(Math.max(...scores));
    const half=r.slice();half[j]/=2;
    const child=sign=>box(mid.map((v,i)=>i===j?v+sign*half[j]:v),half);
    boxes[k]=child(-1);boxes.push(child(1));
  }
}

module.exports=function porttrack({reference:A,target:B,error_source,min_overlap=0.8,coherent}) {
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
  if (coherent!==undefined) out.coherent=coherentPower(coherent,out);
  return out;
};

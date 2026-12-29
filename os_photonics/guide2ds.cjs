'use strict';

const guide2d=require('./guide2d.cjs');
const fdfdmode=require('./fdfdmode.cjs');
const multiport=require('./multiport.cjs');
const power=([r,i])=>r*r+i*i;
const magnitude=z=>Math.hypot(...z);
const sides=['left','right'];

function extract(input,g) {
  const {wavelength_nm,polarization,spacing_nm,dz_nm,tolerance=1e-9}=input;
  const source='guide2d discrete finite-box calculation';
  const section={wavelength_nm,polarization,spacing_nm,dz_nm};
  const leads=sides.map(side=>{
    const index_profile=side==='left'?g[0]:g.at(-1);
    const spec={...section,index_profile};
    const first=fdfdmode(spec);
    if (first.box_count>32) throw new RangeError('too many transverse modes');
    return first.box_count<=1 ? first : fdfdmode({...spec,count:first.box_count});
  });
  const count=Math.max(1,...leads.map(s=>s.box_count));
  const basis=leads.flatMap((lead,i)=>lead.modes.map(m=>({
    side:sides[i],order:m.order,label:sides[i]+'_'+polarization+m.order,
    z_nm:i*(g.length-1)*dz_nm,n_eff:m.n_eff,edge_fraction:m.edge_fraction
  })));
  const channels=basis.map(b=>b.label);
  const reference_planes_nm=basis.map(b=>b.z_nm);
  const n=channels.length;
  if (n>32) throw new RangeError('more than 32 guided channels');
  const meta={...section,source,basis,channels,reference_planes_nm,
    width_nm:g[0].length*spacing_nm,lead_checks:leads.map((s,i)=>({
      side:sides[i],box_count:s.box_count,diagnostics:s.diagnostics,warnings:s.warnings}))};
  if (leads.some(s=>s.modes.length!==s.box_count ||
      s.diagnostics.some(d=>d.status==='unresolved_cutoff' || d.status==='unconverged')))
    return {leads,result:{...meta,status:'unresolved_basis',S:null}};
  if (!n) return {leads,result:{...meta,status:'no_guided_channels',S:null}};

  const trials=[], columns=[];
  for (const {side,order,label} of basis) {
    const solution=guide2d({...section,index_grid:g,side,order,count});
    const incident=channels.map(c=>[Number(c===label),0]);
    const outgoing=[];
    let input_error=0;
    for (let j=0;j<n;j++) {
      const b=basis[j];
      const m=solution[b.side].modes.find(v=>v.order===b.order);
      if (m?.status!=='resolved') return {leads,result:{...meta,status:'unresolved_projection',S:null}};
      const left=b.side==='left';
      const wave=left ? m.forward : m.backward;
      input_error=Math.max(input_error,Math.hypot(wave[0]-incident[j][0],wave[1]));
      outgoing.push(left ? m.backward : m.forward);
    }
    trials.push({incident,outgoing});
    const guided=outgoing.reduce((s,z)=>s+power(z),0);
    const omitted_left=-solution.left.residual_net_W_m;
    const omitted_right=solution.right.residual_net_W_m;
    columns.push({label,input_error,guided,omitted_left,omitted_right,
      omitted:omitted_left+omitted_right,flux_error:1-guided-omitted_left-omitted_right,
      balance_error:solution.balance_error,relative_residual:solution.relative_residual});
  }
  const fit=multiport({channels,source,wavelength_nm,trials,tolerance});
  const {S,reciprocal,reciprocity_error,passive,unitary,unitarity_error,
    max_power_gain,min_power_gain}=fit;
  return {leads,result:{...meta,status:'solved',S,columns,trials,tolerance,
    reciprocal,reciprocity_error,passive,unitary,unitarity_error,
    max_power_gain,min_power_gain,worst_omitted_fraction:1-min_power_gain}};
}

module.exports=function guide2ds(input) {
  const {index_grid:g,padding_cells:p=2,phase_floor=1e-8,min_overlap=0.9,
    wavelength_nm,spacing_nm,dz_nm,polarization}=input;
  const nx=g?.[0]?.length;
  if (!Array.isArray(g) || g.length<2 || g.length>128 || !Number.isInteger(p) || p<1 ||
      !(nx>=3 && nx+2*p<=40) || !g.every(r=>Array.isArray(r) && r.length===nx &&
        r.every(x=>Number.isFinite(x) && x>0)) ||
      ![wavelength_nm,spacing_nm,dz_nm,phase_floor].every(x=>Number.isFinite(x) && x>0) ||
      !(Number.isFinite(min_overlap) && min_overlap>0 && min_overlap<=1) ||
      !['TE','TM'].includes(polarization))
    throw new RangeError('invalid guide, padding, wavelength or comparison thresholds');
  const expanded=g.map(row=>[...Array(p).fill(row[0]),...row,...Array(p).fill(row.at(-1))]);
  const base=extract(input,g), wide=extract(input,expanded);
  const a=base.result, b=wide.result;
  const added=b.channels.filter(c=>!a.channels.includes(c));
  const missing=a.channels.filter(c=>!b.channels.includes(c));
  const common=a.basis.filter(t=>b.channels.includes(t.label));
  const alignment=common.map(({order,side,label})=>{
    const lead=sides.indexOf(side);
    const profile=base.leads[lead].index_profile;
    const te=polarization==='TE';
    const field=s=>s.leads[lead].modes.find(m=>m.order===order).fields[te?'E_V_m':'H_A_m'];
    const x=field(base), y=field(wide);
    const weight=n=>te ? 1 : 1/(n*n);
    const norm=(v,indices)=>v.reduce((sum,[u],i)=>sum+weight(indices[i])*u*u,0);
    const cross=x.reduce((sum,[u],i)=>sum+weight(profile[i])*u*y[i+p][0],0);
    const overlap=cross/Math.sqrt(norm(x,profile)*norm(y,wide.leads[lead].index_profile));
    return {label,sign:Math.sign(overlap),overlap_power:overlap**2,
      comparable:overlap**2>=min_overlap};
  });
  // A sign change at one port affects both incident and outgoing coordinates.
  const changes=[];
  if (a.S && b.S) for (const output of alignment) for (const drive of alignment) {
    const from=drive.label, to=output.label;
    const x=a.S[a.channels.indexOf(to)][a.channels.indexOf(from)];
    const raw=b.S[b.channels.indexOf(to)][b.channels.indexOf(from)];
    if (!output.comparable || !drive.comparable) {
      changes.push({from,to,status:'weak_overlap',power_delta:null,phase_delta_rad:null});
      continue;
    }
    const y=raw.map(z=>z*output.sign*drive.sign);
    const strong=Math.min(magnitude(x),magnitude(y))>=phase_floor;
    changes.push({from,to,status:strong?'compared':'low_amplitude',
      power_delta:power(y)-power(x),complex_delta:Math.hypot(x[0]-y[0],x[1]-y[1]),
      phase_delta_rad:strong ? Math.atan2(y[1]*x[0]-y[0]*x[1],y[0]*x[0]+y[1]*x[1]) : null});
  }
  return {method:'guided-box-scattering-matrix',...a,wide:b,comparison:{
    padding_cells:p,phase_floor,min_overlap,added,missing,alignment,changes,
    same_channels:!!(a.S && b.S) && !added.length && !missing.length}};
};

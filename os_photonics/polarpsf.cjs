'use strict';

const psf=require('./psf.cjs');
const positive=x=>Number.isFinite(x)&&x>0;
const vector=(x,n)=>Array.isArray(x)&&x.length===n&&x.every(Number.isFinite);
const norm=([a,b])=>a*a+b*b;
const scale=([a,b],t)=>[a*t,b*t];
const add=([a,b],[c,d])=>[a+c,b+d];
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const conj=([a,b])=>[a,-b];
const dot=(row,v)=>add(mul(row[0],v[0]),mul(row[1],v[1]));

// C_xy = (U+iV)/2. Each eigenvector is coherent over the entire pupil.
// Keeping a single decomposition across positions preserves relative phase.
function modes(stokes) {
  if (!vector(stokes,4)||stokes[0]<=0) throw Error('expected positive Stokes power');
  const [I,Q,U,V]=stokes, polarized=Math.hypot(Q,U,V);
  if (polarized>I*(1+1e-14)) throw Error('unphysical Stokes vector');
  const p=Math.min(I,polarized), transverse=Math.hypot(U,V);
  const theta=Math.atan2(transverse,Q)/2;
  const c=transverse?Math.cos(theta):Number(Q>=0);
  const s=transverse?Math.sin(theta):Number(Q<0);
  const phase=transverse?[U/transverse,-V/transverse]:[1,0];
  return [
    {power:I/2+p/2,v:[[c,0],scale(phase,s)]},
    {power:(I-p)/2,v:[[-s,0],scale(phase,c)]}
  ].filter(m=>m.power>0);
}

function normalized(J,front,out) {
  if (!Array.isArray(J)||J.length!==2||
      !J.every(row=>Array.isArray(row)&&row.length===2&&row.every(z=>vector(z,2))))
    throw Error('expected 2x2 complex Jones matrix');
  return J.map((row,i)=>row.map((z,j)=>scale(z,Math.sqrt(out[i]/front[j]))));
}

module.exports=function polarpsf({frame,source,stokes_W,jones,angle_deg,port,incident_n:n=1,
    substrate_n,points_m,center_m,area_m2,opd_m,amplitude,mask,analyzer,
    wavelength_nm,focal_length_m,x_m,y_m}) {
  const states=modes(stokes_W);
  if (!['reflection','transmission'].includes(port)||!positive(n)||!Number.isFinite(angle_deg)||
      Math.abs(angle_deg)>=90||!positive(wavelength_nm)||!positive(focal_length_m)||
      !vector(center_m,3)||frame!=='bench'||typeof source!=='string'||!source.trim())
    throw Error('invalid bench, source, geometry or port');
  if (analyzer!==undefined&&(!Array.isArray(analyzer)||analyzer.length!==2||
      !analyzer.every(z=>vector(z,2))||Math.abs(norm(analyzer[0])+norm(analyzer[1])-1)>1e-12))
    throw Error('analyzer must be a unit complex two-vector');
  for (const axis of [x_m,y_m]) {
    if (!Array.isArray(axis)||!axis.length||!axis.every((v,i)=>Number.isFinite(v)&&(!i||v>axis[i-1])))
      throw Error('invalid focal coordinates');
  }
  const count=points_m?.length, aligned=a=>Array.isArray(a)&&a.length===count;
  if (!aligned(points_m)||!count||![jones,area_m2,opd_m].every(aligned)||
      (amplitude!==undefined&&!aligned(amplitude))||(mask!==undefined&&!aligned(mask)))
    throw Error('inconsistent pupil arrays');
  const angle=angle_deg*Math.PI/180, c=Math.cos(angle);
  const no=port==='reflection'?n:substrate_n;
  if (!positive(no)) throw Error('expected real positive exit index');
  const q2=no*no-(n*Math.sin(angle))**2;
  if (!(q2>1e-14*no*no)) throw Error('propagating output required');
  const q=Math.sqrt(q2),front=[n/c,n*c],out=port==='reflection'?front:[no*no/q,q];
  const lambda=wavelength_nm*1e-9;
  const amp=amplitude===undefined?Array(count).fill(1):amplitude;
  let total=0,blocked=0,missing=0;
  const missing_indices=[];
  const matrices=points_m.map((point,i)=>{
    if (!vector(point,3)||point[2]!==center_m[2]||!positive(area_m2[i])||
        !Number.isFinite(amp[i])||amp[i]<0||(opd_m[i]!==null&&!Number.isFinite(opd_m[i]))||
        (mask!==undefined&&typeof mask[i]!=='boolean')) throw Error('invalid pupil sample');
    const weight=area_m2[i]*amp[i]**2;
    total+=weight;
    if (!weight|| (mask&&!mask[i])) { blocked+=weight; return null; }
    if (opd_m[i]===null||jones[i]===null) {
      missing_indices.push(i);
      missing+=weight;
      return null;
    }
    return normalized(jones[i],front,out);
  });
  if (!positive(total)) throw Error('invalid input illumination');
  const blank=()=>y_m.map(()=>x_m.map(()=>[0,0,0,0]));
  const image=blank(), analyzed=analyzer?y_m.map(()=>x_m.map(()=>0)):null;
  const projection=analyzer?.map(conj);
  const diagnostics=[];
  let output_W=0, analyzer_W=0;
  for (const {power,v} of states) {
    const pairs=matrices.map((J,i)=>J?J.map(row=>scale(dot(row,v),amp[i])):[[0,0],[0,0]]);
    const energy=fn=>power*(pairs.reduce((sum,e,i)=>sum+area_m2[i]*norm(fn(e)),0)/total);
    if (projection) analyzer_W+=energy(e=>dot(projection,e));
    const channels=[0,1].map(channel=>{
      const watts=energy(e=>e[channel]);
      if (!Number.isFinite(watts)) throw Error('unresolved channel power');
      output_W+=watts;
      if (!watts) return null;
      const field=pairs.map(e=>e[channel]);
      const image=psf({frame,source,wavelength_nm,n:no,focal_length_m,points_m,center_m,area_m2,x_m,y_m,
        amplitude:field.map(z=>Math.hypot(...z)),
        opd_m:field.map(([a,b],i)=>matrices[i]?
          opd_m[i]%lambda+lambda*Math.atan2(b,a)/(2*Math.PI):null)});
      diagnostics.push({mode_power_W:power,channel,channel_power_W:watts,
        window_fraction:image.window_fraction,...image.diagnostics});
      // Restore each channel's absolute scale before forming cross terms.
      return image.field_per_m.map(row=>row.map(z=>scale(z,Math.sqrt(watts))));
    });
    image.forEach((row,j)=>row.forEach((stokes,i)=>{
      const x=channels[0]?.[j][i]??[0,0],y=channels[1]?.[j][i]??[0,0];
      const [a,b]=mul(x,conj(y));
      stokes[0]+=norm(x)+norm(y);
      stokes[1]+=norm(x)-norm(y);
      stokes[2]+=2*a;
      stokes[3]+=2*b;
      if (projection) analyzed[j][i]+=norm(dot(projection,[x,y]));
      if (!stokes.every(Number.isFinite)||(projection&&!Number.isFinite(analyzed[j][i])))
        throw Error('unresolved focal Stokes density');
    }));
  }
  if (![output_W,analyzer_W].every(Number.isFinite)) throw Error('output power overflow');
  const incident=stokes_W[0];
  const unknown=missing_indices.length>0;
  const darkUnknown=unknown&&!matrices.some(Boolean);
  return {frame,source,port,x_m,y_m,status:darkUnknown?'no_data':unknown?'partial_pupil':'sampled',
    incident_W:incident,blocked_W:incident*(blocked/total),missing_incident_W:incident*(missing/total),
    missing_indices,output_W:unknown?null:output_W,covered_output_W:output_W,
    analyzer_W:projection&&!unknown?analyzer_W:null,covered_analyzer_W:projection?analyzer_W:null,
    stokes_W_m2:darkUnknown?null:image,analyzer_W_m2:darkUnknown?null:analyzed,
    mode_powers_W:states.map(s=>s.power),diagnostics};
};

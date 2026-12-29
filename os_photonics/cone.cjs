'use strict';

const film=require('./film.cjs');
const rad=Math.PI/180;
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
const cross=([a,b,c],[x,y,z])=>[b*z-c*y,c*x-a*z,a*y-b*x];
const mix=(x,a,y,b)=>x.map((v,i)=>a*v+b*y[i]);
const positive=x=>Number.isFinite(x)&&x>0;
const vec=v=>Array.isArray(v)&&v.length===3&&v.every(Number.isFinite);
const array=(n,f)=>Array.from({length:n},(_,i)=>f(i));

function directions(half,rings,count,edge) {
  if (half===0) return [{k:[0,0,1],X:[1,0,0],Y:[0,1,0],weight:1}];
  const weights=array(rings,i=>edge**((i+0.5)/rings));
  const total=count*weights.reduce((a,b)=>a+b,0);
  const rays=[];
  for (let i=0;i<rings;i++) {
    const s=Math.sin(half*rad)*Math.sqrt((i+0.5)/rings);
    const c=Math.sqrt(1-s*s), gap=s*s/(1+c);
    for (let j=0;j<count;j++) {
      const phi=2*Math.PI*j/count, u=Math.cos(phi), v=Math.sin(phi);
      // Shortest rotation taking lab +z to the incident direction.
      const X=[1-gap*u*u,-gap*u*v,-s*u];
      const Y=[-gap*u*v,1-gap*v*v,-s*v];
      rays.push({k:[s*u,s*v,c],X,Y,weight:weights[i]/total});
    }
  }
  return rays;
}

function rotate([I,Q,U,V],c,s,weight) {
  const a=c*c-s*s,b=2*c*s;
  return [I,a*Q+b*U,a*U-b*Q,V].map(x=>x*weight);
}

// Output in a right-handed (p,s,k) frame. Radiometric coefficients
// supply the magnitude. Tangential p reverses on reflection.
function stokes(input,P,S,key) {
  const [I,Q,U,V]=input;
  const [a,b]=P[key], [x,y]=S[key];
  const power=key==='r'?'R':'T';
  const p=P[power]*(I+Q)/2, s=S[power]*(I-Q)/2;
  const f=Math.sqrt(P[power]*S[power]);
  const phase=Math.atan2(b,a)-Math.atan2(y,x)+(key==='r'?Math.PI:0);
  const c=f*Math.cos(phase), d=f*Math.sin(phase);
  return [p+s,p-s,c*U-d*V,d*U+c*V];
}

function empty() { return array(3,()=>array(3,()=>[0,0])); }

// Power-weighted laboratory correlation of mutually independent directions.
// The displacement is the first observation point minus the second.
function correlate(matrix,[I,Q,U,V],p,s,k,n,w,delta) {
  const phase=2*Math.PI*n/w*dot(k,delta);
  const c=Math.cos(phase),d=Math.sin(phase);
  for (let i=0;i<3;i++) for (let j=0;j<3;j++) {
    const x=((I+Q)*p[i]*p[j]+(I-Q)*s[i]*s[j]+U*(p[i]*s[j]+s[i]*p[j]))/2;
    const y=V*(p[i]*s[j]-s[i]*p[j])/2;
    matrix[i][j][0]+=c*x-d*y;
    matrix[i][j][1]+=d*x+c*y;
  }
}

function checkLine({band,wavelength_nm:w,stokes_W:input}) {
  if (typeof band!=='string'||!band.trim()||!positive(w)||
      !Array.isArray(input)||input.length!==4||!input.every(Number.isFinite)||
      !positive(input[0])||Math.hypot(...input.slice(1))>input[0]*(1+1e-14))
    throw Error('expected band, positive vacuum wavelength and physical Stokes vector');
}

function evaluate(lines,rays,options,distributions) {
  const {normal,stack,baselines_nm,summary,angle_limits_deg,edges,half}=options;
  const bands=new Map();
  const results=lines.map(({line:{band,wavelength_nm:w,stokes_W:input},custom})=>{
    if (!bands.has(band)) bands.set(band,{incident_W:0,reflected_W:0,transmitted_W:0,
      absorbed_W:0,outside_limits_W:0});
    const sum=bands.get(band);
    if (!custom) sum.incident_W+=input[0];
    const samples=summary?null:[];
    const correlations=baselines_nm.map(delta_nm=>({delta_nm,incident_W:empty(),reflected_W:empty()}));
    for (const {k,X,Y,weight,measured,index} of (custom||rays)) {
      if (custom) sum.incident_W+=measured[0];
      const cos=dot(k,normal), tangent=cross(normal,k), sin=Math.hypot(...tangent);
      const angle_deg=Math.atan2(sin,cos)/rad;
      const s=sin>1e-14?tangent.map(x=>x/sin):Y, p=cross(s,k);
      const incident=rotate(measured||input,dot(p,X),dot(p,Y),weight);
      const solve=polarization=>film({...stack,angle_deg,wavelength_nm:w,polarization});
      const P=solve('p'), S=solve('s');
      const reflected=stokes(incident,P,S,'r');
      const [I,Q]=incident;
      if (distributions) {
        if (!distributions.has(band)) distributions.set(band,distribution(edges));
        record(distributions.get(band),edges,angle_deg,k,I,half);
      }
      const transmitted_W=((I+Q)*P.T+(I-Q)*S.T)/2;
      const absorbed_W=((I+Q)*P.A+(I-Q)*S.A)/2;
      sum.reflected_W+=reflected[0];
      sum.transmitted_W+=transmitted_W;
      sum.absorbed_W+=absorbed_W;
      if (angle_deg<angle_limits_deg[0]-1e-12||angle_deg>angle_limits_deg[1]+1e-12)
        sum.outside_limits_W+=I;
      const out=mix(k,1,normal,-2*cos), pr=cross(s,out);
      const n=P.indices[0][0];
      for (const item of correlations) {
        correlate(item.incident_W,incident,p,s,k,n,w,item.delta_nm);
        correlate(item.reflected_W,reflected,pr,s,out,n,w,item.delta_nm);
      }
      if (samples) {
        const [ns,loss]=P.indices.at(-1);
        const st=n*sin/ns;
        const kt=!loss&&st<1?mix(cross(s,normal),st,normal,Math.sqrt(1-st*st)):null;
        samples.push({...(custom?{index}:{}),k,s,p,angle_deg,incident_stokes_W:incident,reflected_k:out,
          reflected_stokes_W:reflected,transmitted_k:kt,
          transmitted_stokes_W:kt?stokes(incident,P,S,'t'):null,transmitted_W,absorbed_W});
      }
    }
    for (const {incident_W,reflected_W} of correlations)
      if (![...incident_W.flat(2),...reflected_W.flat(2)].every(Number.isFinite))
        throw Error('unresolved spatial correlation');
    return {band,wavelength_nm:w,samples,correlations};
  });
  for (const b of bands.values()) {
    b.balance_error_W=b.incident_W-b.reflected_W-b.transmitted_W-b.absorbed_W;
    if (!Object.values(b).every(Number.isFinite)) throw Error('unresolved cone power');
  }
  return {bands:Object.fromEntries(bands),lines:results};
}

function distribution(edges) {
  return {histogram_W:array(edges.length-1,()=>0),mean_deg:0,m2:0,power_W:0,
    min_deg:90,max_deg:0,outside_cone_W:0};
}

function record(d,edges,angle,k,power,half) {
  const bin=edges.findIndex((v,i)=>i>0 && angle<v-1e-12);
  d.histogram_W[bin<0?d.histogram_W.length-1:bin-1]+=power;
  d.power_W+=power;
  const delta=angle-d.mean_deg;
  d.mean_deg+=delta*(power/d.power_W);
  d.m2+=power*delta*(angle-d.mean_deg);
  d.min_deg=Math.min(d.min_deg,angle);
  d.max_deg=Math.max(d.max_deg,angle);
  if (Math.atan2(Math.hypot(k[0],k[1]),k[2])/rad>half+1e-12) d.outside_cone_W+=power;
}

function stats({m2,...d}) {
  if (!Number.isFinite(m2)) throw Error('unresolved angular statistics');
  return {...d,std_deg:Math.sqrt(Math.max(0,m2/d.power_W))};
}

function compare(empirical,lines,rays,options) {
  const {source,kind,samples,edges_deg:edges=[0,15,30,45,60,75,90]}=empirical;
  if (typeof source!=='string'||!source.trim()||!['measured','synthetic'].includes(kind)||
      !Array.isArray(samples)||!samples.length) throw Error('expected empirical pupil samples with provenance');
  if (!Array.isArray(edges)||edges[0]!==0||edges.at(-1)!==90||
      !edges.every((x,i)=>Number.isFinite(x)&&(!i||x>edges[i-1])))
    throw Error('expected increasing incidence edges from 0 to 90 degrees');
  const groups=new Map(), coverage=new Map(), uncovered=[];
  const key=l=>JSON.stringify([l.band,l.wavelength_nm]);
  function totals(band) {
    if (!coverage.has(band)) coverage.set(band,{nominal_W:0,empirical_W:0,
      matched_nominal_W:0,matched_empirical_W:0});
    return coverage.get(band);
  }
  for (const line of lines) {
    totals(line.band).nominal_W+=line.stokes_W[0];
    if (!groups.has(key(line))) groups.set(key(line),{line,custom:[]});
  }
  samples.forEach((sample,index)=>{
    checkLine(sample);
    const {band,k,stokes_W:measured}=sample;
    if (!vec(k)||Math.abs(Math.hypot(...k)-1)>1e-10) throw Error('expected unit direction k');
    const unit=k.map(x=>x/Math.hypot(...k));
    const sum=totals(band), group=groups.get(key(sample));
    sum.empirical_W+=measured[0];
    if (!group || unit[2]<=0 || dot(unit,options.normal)<=1e-14) {
      uncovered.push({index,power_W:measured[0],reason:!group?'unmatched_line':'not_forward'});
      return;
    }
    const [x,y,z]=unit, a=1/(1+z);
    const X=[1-x*x*a,-x*y*a,-x], Y=[-x*y*a,1-y*y*a,-y];
    group.custom.push({index,k:unit,X,Y,weight:1,measured});
    sum.matched_empirical_W+=measured[0];
  });
  const missing_nominal_indices=[];
  const matched=lines.filter((line,i)=>{
    if (!groups.get(key(line)).custom.length) { missing_nominal_indices.push(i); return false; }
    totals(line.band).matched_nominal_W+=line.stokes_W[0];
    return true;
  });
  const nd=new Map(), ed=new Map();
  const opts={...options,edges};
  const nominal=evaluate(matched.map(line=>({line})),rays,{...opts,summary:true,baselines_nm:[]},nd);
  const measured=evaluate([...groups.values()].filter(g=>g.custom.length),null,opts,ed);
  const bands=new Map();
  for (const [band,c] of coverage) {
    if (!Object.values(c).every(Number.isFinite)) throw Error('unresolved input coverage');
    const result={coverage:{...c,
      nominal_fraction:c.nominal_W?c.matched_nominal_W/c.nominal_W:null,
      empirical_fraction:c.empirical_W?c.matched_empirical_W/c.empirical_W:null},matched:null};
    if (nd.has(band)) {
      const a=nominal.bands[band], b=measured.bands[band];
      const nominal_angles=stats(nd.get(band)), empirical_angles=stats(ed.get(band));
      result.matched={nominal:a,empirical:b,nominal_angles,empirical_angles,
        mean_shift_deg:empirical_angles.mean_deg-nominal_angles.mean_deg,
        transmission_shift:b.transmitted_W/b.incident_W-a.transmitted_W/a.incident_W,
        reflection_shift:b.reflected_W/b.incident_W-a.reflected_W/a.incident_W};
    }
    bands.set(band,result);
  }
  return {kind,source,edges_deg:edges,bands:Object.fromEntries(bands),
    lines:measured.lines,uncovered,missing_nominal_indices};
}

module.exports=function cone({source,stack,lines,tilt_deg:tilt,azimuth_deg=0,half_angle_deg:half,
                              rings=4,azimuths=12,edge_irradiance=1,angle_limits_deg=[0,90],
                              baselines_nm=[],summary=false,empirical}) {
  if (typeof source!=='string'||!source.trim()||!stack||!Array.isArray(lines)||!lines.length)
    throw Error('expected source, film stack and spectral lines');
  if (![tilt,half,azimuth_deg].every(Number.isFinite)||tilt<0||half<0||tilt+half>=90)
    throw Error('all rays must enter the front face');
  if (![rings,azimuths].every(x=>Number.isSafeInteger(x)&&x>0) ||
      !positive(edge_irradiance)||edge_irradiance>1) throw Error('invalid cone quadrature');
  if (!Array.isArray(angle_limits_deg)||angle_limits_deg.length!==2 ||
      !angle_limits_deg.every(Number.isFinite)||angle_limits_deg[0]<0||
      angle_limits_deg[1]>90||angle_limits_deg[0]>angle_limits_deg[1])
    throw Error('expected angular interval in degrees');
  if (!Array.isArray(baselines_nm)||!baselines_nm.every(vec)) throw Error('invalid baselines');
  const phi=azimuth_deg*rad;
  const normal=[Math.sin(tilt*rad)*Math.cos(phi),Math.sin(tilt*rad)*Math.sin(phi),Math.cos(tilt*rad)];
  const range=[Math.max(0,tilt-half),tilt+half];
  const margins=[range[0]-angle_limits_deg[0],angle_limits_deg[1]-range[1]];
  const rays=directions(half,rings,azimuths,edge_irradiance);
  lines.forEach(checkLine);
  const options={normal,stack,baselines_nm,summary,angle_limits_deg,half};
  const result=evaluate(lines.map(line=>({line})),rays,options);
  return {source,normal,angle_range_deg:range,angular_margins_deg:margins,
    directions_per_line:rays.length,...result,
    ...(empirical===undefined?{}:{comparison:compare(empirical,lines,rays,options)})};
};

'use strict';

const film=require('./film.cjs');
const psf=require('./psf.cjs');
const {indexAt}=require('./materials.cjs');
const positive=x=>Number.isFinite(x)&&x>0;
const finite3=x=>Array.isArray(x)&&x.length===3&&x.every(Number.isFinite);

module.exports=function coatedpupil({source,frame,stack,thickness_nm,angle_deg,polarization,
    wavelength_nm,points_m,center_m,area_m2,opd_m,amplitude,mask,power_W,
    focal_length_m,x_m,y_m,amplitude_floor=1e-14}) {
  if (frame!=='bench'||typeof source!=='string'||!source.trim()||!finite3(center_m)||
      !positive(power_W)||!positive(wavelength_nm)||!positive(focal_length_m)||
      !Number.isFinite(angle_deg)||Math.abs(angle_deg)>=90||!['s','p'].includes(polarization)||
      !Number.isFinite(amplitude_floor)||amplitude_floor<0)
    throw Error('invalid bench, source, power, geometry or polarization');
  const layers=stack?.layers??[];
  const count=points_m?.length;
  const aligned=x=>Array.isArray(x)&&x.length===count;
  if (!count||!Array.isArray(points_m)||!Array.isArray(layers)||
      ![opd_m,area_m2,thickness_nm].every(aligned)||(amplitude!==undefined&&!aligned(amplitude))||
      (mask!==undefined&&!aligned(mask))) throw Error('inconsistent pupil arrays');
  for (const axis of [x_m,y_m]) {
    if (!Array.isArray(axis)||!axis.length||!axis.every((v,i)=>Number.isFinite(v)&&(!i||v>axis[i-1])))
      throw Error('expected increasing focal axes');
  }
  const [n,k]=indexAt(stack.incident_n??1,wavelength_nm);
  if (k!==0) throw Error('lossless incident and return medium required');

  const amps=amplitude===undefined?Array(count).fill(1):amplitude;
  const weights=points_m.map((point,i)=>{
    const row=thickness_nm[i];
    if (!finite3(point)||point[2]!==center_m[2]||!positive(area_m2[i])||
        !Number.isFinite(amps[i])||amps[i]<0||(mask!==undefined&&typeof mask[i]!=='boolean')||
        (opd_m[i]!==null&&!Number.isFinite(opd_m[i]))||
        (row!==null&&(!Array.isArray(row)||row.length!==layers.length||
          !row.every(d=>Number.isFinite(d)&&d>=0))))
      throw Error('invalid pupil point, weight, OPD or local thickness row');
    return mask&&!mask[i]?0:area_m2[i]*amps[i]**2;
  });
  const total=weights.reduce((s,x)=>s+x,0);
  if (!positive(total)) throw Error('no illuminated pupil');
  const lambda=wavelength_nm*1e-9;
  const layer_absorbed_W=layers.map(()=>0);
  let covered_reflected_W=0,covered_transmitted_W=0,unknown_incident_W=0;
  let psf_power_W=0,missing_phase_W=0,weak_reflection_W=0;
  const selected=[],paths=[],magnitudes=[];
  const samples=weights.map((weight,i)=>{
    if (!weight) return {status:'excluded',incident_W:0};
    const incident_W=power_W*(weight/total);
    if (thickness_nm[i]===null) {
      unknown_incident_W+=incident_W;
      return {status:'missing_thickness',incident_W};
    }
    const response=film({...stack,angle_deg,polarization,wavelength_nm,
      layers:layers.map((layer,j)=>({...layer,thickness_nm:thickness_nm[i][j]}))});
    const {r,R,T,A}=response;
    const reflected_W=incident_W*R, magnitude=Math.hypot(...r);
    covered_reflected_W+=reflected_W;
    covered_transmitted_W+=incident_W*T;
    response.fields.forEach((entry,j)=>{layer_absorbed_W[j]+=incident_W*entry.A;});
    const sample={incident_W,r,reflected_W,transmitted_W:incident_W*T,absorbed_W:incident_W*A};
    if (magnitude<=amplitude_floor) {
      weak_reflection_W+=reflected_W;
      return {...sample,status:'weak_reflection'};
    }
    if (opd_m[i]===null) {
      missing_phase_W+=reflected_W;
      return {...sample,status:'missing_opd'};
    }
    // Local film r already contains interference relative to the common
    // entrance plane. Add only the independent external OPD, modulo lambda.
    const phase=Math.atan2(r[1],r[0]);
    selected.push(i);
    magnitudes.push(amps[i]*magnitude);
    paths.push((opd_m[i]%lambda)+lambda*phase/(2*Math.PI));
    psf_power_W+=reflected_W;
    return {...sample,status:'used',r_phase_rad:phase};
  });
  const covered_absorbed_W=layer_absorbed_W.reduce((a,b)=>a+b,0);
  const balance_error_W=power_W-unknown_incident_W-covered_reflected_W-
    covered_transmitted_W-covered_absorbed_W;
  if (![balance_error_W,psf_power_W,missing_phase_W,weak_reflection_W].every(Number.isFinite))
    throw Error('unresolved optical power');

  const partial=unknown_incident_W>0||missing_phase_W>0||weak_reflection_W>0;
  const image=selected.length?psf({source,frame,center_m,wavelength_nm,n,focal_length_m,x_m,y_m,
    points_m:selected.map(i=>points_m[i]),area_m2:selected.map(i=>area_m2[i]),
    amplitude:magnitudes,opd_m:paths}):null;
  if (image && partial) {
    const area=weights.reduce((s,v,i)=>s+(v?area_m2[i]:0),0);
    image.status='partial_pupil';
    image.coverage=image.used_area_m2/area;
    image.missing_indices=samples.flatMap((s,i)=>['used','excluded'].includes(s.status)?[]:[i]);
  }
  const irradiance_W_m2=image?.psf_per_m2.map(row=>row.map(v=>{
    if (!Number.isFinite(v*psf_power_W)) throw Error('unresolved irradiance');
    return v*psf_power_W;
  }))??null;
  return {source,frame,status:!image?'no_resolved_field':partial?'partial_pupil':'sampled',
    power_W,samples,unknown_incident_W,missing_phase_W,weak_reflection_W,
    covered_reflected_W,covered_transmitted_W,covered_absorbed_W,covered_layer_absorbed_W:layer_absorbed_W,
    reflected_W:unknown_incident_W?null:covered_reflected_W,
    transmitted_W:unknown_incident_W?null:covered_transmitted_W,
    absorbed_W:unknown_incident_W?null:covered_absorbed_W,
    balance_error_W,psf_power_W,psf:image,irradiance_W_m2};
};

"use strict";

const detector=require("./detector.cjs");
const positive=x=>Number.isFinite(x)&&x>0;
const nonnegative=x=>Number.isFinite(x)&&x>=0;
const named=x=>typeof x==="string"&&x.trim();
const provenance=r=>named(r.source)&&["synthetic","measured"].includes(r.kind);
const pair=(a,p)=>Array.isArray(a)&&a.length===2&&a.every(p);
const array=(n,f)=>Array.from({length:n},(_,i)=>f(i));

module.exports=function pixelcal({prediction,calibration:c,observations}) {
  const model=prediction.task==="detector"?detector(prediction):prediction;
  const {shape,center_m:center,pitch_m:pitch,active_m:active,pixel_W:expected,
    pixel_coverage:coverage}=model;
  if (!named(model.source)||!pair(shape,x=>Number.isSafeInteger(x)&&x>0)||
      !pair(center,Number.isFinite)||!pair(pitch,positive)||!pair(active,positive)||
      active.some((v,i)=>v>pitch[i])) throw Error("supply calibrated detector geometry and source");
  if (!provenance(c)||!named(c.instrument)||!positive(c.exposure_s)||!positive(c.wavelength_nm)||
      !positive(c.flat_W_m2)||!nonnegative(c.flat_sigma_W_m2)||
      !Array.isArray(observations)||!observations.length) throw Error("invalid calibration metadata");
  const [ny,nx]=shape, area=active[0]*active[1];
  if (!positive(area)||!positive(area*c.flat_W_m2))
    throw Error("unresolved active area or flat power");
  const matrix=f=>array(ny,j=>array(nx,i=>f(j,i)));
  function validate(values,test,name) {
    if (!Array.isArray(values)||values.length!==ny||!values.every(row=>
      Array.isArray(row)&&row.length===nx&&row.every(v=>v===null||test(v))))
      throw Error("invalid map "+name);
  }
  const ids=new Set();
  function register(id) {
    if (!named(id)||ids.has(id.trim())) throw Error("distinct dark, flat and observation ids required");
    ids.add(id.trim());
  }
  function coordinates(record) {
    for (const key of ["shape","center_m","pitch_m","active_m"]) {
      const a=record[key];
      if (a!==undefined&&(!pair(a,Number.isFinite)||a.some((v,i)=>v!==model[key][i])))
        throw Error("calibration and measurement geometry must match the prediction");
    }
    for (const key of ["instrument","wavelength_nm","exposure_s"]) {
      if (record[key]!==undefined&&record[key]!==c[key]) throw Error("acquisition settings mismatch");
    }
  }
  coordinates(c);
  register(c.dark_id);
  register(c.flat_id);
  validate(expected,nonnegative,"pixel_W");
  validate(coverage,v=>nonnegative(v)&&v<=1+1e-10,"pixel_coverage");
  const maps={dark_DN:Number.isFinite,dark_sigma_DN:nonnegative,flat_DN:Number.isFinite,
    flat_sigma_DN:nonnegative,read_sigma_DN:positive,electrons_per_DN:positive,saturation_DN:positive};
  for (const [key,test] of Object.entries(maps)) validate(c[key],test,key);
  for (const obs of observations) {
    coordinates(obs);
    register(obs.id);
    if (!provenance(obs)||!["fit","holdout"].includes(obs.split))
      throw Error("expected observation source, kind and split");
    validate(obs.raw_DN,Number.isFinite,"raw_DN");
  }
  const matched=matrix((j,i)=>expected[j][i]!==null&&coverage[j][i]!==null&&
    Math.abs(coverage[j][i]-1)<=1e-12);
  const cal=matrix((j,i)=>{
    if (Object.keys(maps).some(k=>c[k][j][i]===null)) return {status:"missing_calibration"};
    const dark=c.dark_DN[j][i], flat=c.flat_DN[j][i], limit=c.saturation_DN[j][i];
    if (dark>=limit||flat>=limit) return {status:"saturated_calibration"};
    const gain=flat-dark;
    if (!positive(gain)) return {status:"nonpositive_flat"};
    const predicted=matched[j][i]?dark+gain*expected[j][i]/(area*c.flat_W_m2):null;
    if (!positive(gain/(area*c.flat_W_m2))||(predicted!==null&&!Number.isFinite(predicted))) throw Error("unresolved predicted DN");
    return {status:"usable",predicted_DN:predicted,predicted_saturated:predicted===null?null:predicted>=limit,
      response_DN_per_W:gain/(area*c.flat_W_m2)};
  });
  const frames=observations.map(({id,kind,source,split,raw_DN})=>{
    let count=0,total=0,independent=0,shared=0,modelTotal=0;
    const terms=[];
    const pixels=matrix((j,i)=>{
      const raw=raw_DN[j][i], info=cal[j][i];
      const flags=[];
      if (!matched[j][i]) flags.push("uncovered");
      if (info.status!=="usable") flags.push(info.status);
      if (raw===null) flags.push("missing_reading");
      else if (c.saturation_DN[j][i]!==null&&raw>=c.saturation_DN[j][i]) flags.push("saturated");
      if (flags.length) return {flags,power_W:null,sigma_W:null,irradiance_W_m2:null,
        sigma_W_m2:null,residual_W:null,z:null};

      const dark=c.dark_DN[j][i], span=c.flat_DN[j][i]-dark;
      const ratio=(raw-dark)/span;
      const irradiance=ratio*c.flat_W_m2;
      // Raw sample shot noise uses the nonnegative photoelectron estimate.
      // Do not truncate the signed, dark-subtracted measurement itself.
      const shot=Math.sqrt(Math.max(0,raw-dark)/c.electrons_per_DN[j][i]);
      const local=c.flat_W_m2/span*Math.hypot(c.read_sigma_DN[j][i],shot,
        (ratio-1)*c.dark_sigma_DN[j][i],ratio*c.flat_sigma_DN[j][i]);
      const common=ratio*c.flat_sigma_W_m2;
      const sigma=Math.hypot(local,common);
      const power=irradiance*area, residual=power-expected[j][i];
      const z=residual/(sigma*area);
      if (!positive(local*area)||!positive(sigma*area)||![power,residual,z].every(Number.isFinite))
        throw Error("unresolved calibrated pixel");
      count++;
      total+=power;
      modelTotal+=expected[j][i];
      independent=Math.hypot(independent,local*area);
      shared+=common*area;
      terms.push([residual/(local*area),common/local]);
      return {flags,power_W:power,sigma_W:sigma*area,irradiance_W_m2:irradiance,
        sigma_W_m2:sigma,independent_sigma_W:local*area,common_loading_W:common*area,
        residual_W:residual,z};
    });
    // C = diag(local variance) + common loading times its transpose.
    // Profile the one shared flat-standard perturbation with a unit prior.
    const pull=terms.reduce((s,[r,u])=>s+r*u,0)/terms.reduce((s,[,u])=>s+u*u,1);
    const chi2=terms.reduce((s,[r,u])=>s+(r-u*pull)**2,pull*pull);
    const sigma=Math.hypot(independent,shared);
    if (![total,modelTotal,sigma,chi2].every(Number.isFinite)) throw Error("unresolved frame sum");
    return {id,kind,source,split,pixels,usable_count:count,excluded_count:nx*ny-count,
      usable_power_W:count?total:null,usable_sigma_W:count?sigma:null,
      usable_prediction_W:count?modelTotal:null,chi2:count?chi2:null,
      active_W:count===nx*ny?total:null,active_sigma_W:count===nx*ny?sigma:null};
  });
  const split_ids={fit:[],holdout:[]};
  for (const frame of frames) split_ids[frame.split].push(frame.id);
  return {split_ids,shape,center_m:center,pitch_m:pitch,active_m:active,active_area_m2:area,
    x_m:array(nx,i=>center[0]+(i-(nx-1)/2)*pitch[0]),
    y_m:array(ny,j=>center[1]+(j-(ny-1)/2)*pitch[1]),
    calibration:{source:c.source,kind:c.kind,instrument:c.instrument,dark_id:c.dark_id,
      flat_id:c.flat_id,exposure_s:c.exposure_s,wavelength_nm:c.wavelength_nm,
      flat_W_m2:c.flat_W_m2,flat_sigma_W_m2:c.flat_sigma_W_m2,pixels:cal},
    prediction:{source:model.source,status:model.status??null,pixel_coverage:coverage,
      diagnostics:model.diagnostics??null},frames};
};

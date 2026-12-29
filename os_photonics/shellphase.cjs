"use strict";
const shellimage=require("./shellimage.cjs");
const interferogram=require("./interferogram.cjs");
const named=x=>typeof x==="string"&&x.trim();
const positive=x=>Number.isFinite(x)&&x>0;

// Weighted sine/cosine Gram matrix after projecting out the unknown DC.
// Smallest singular value relative to the constant column diagnoses
// missing quadratures, even with unequal per-frame uncertainties.
function phaseCoverage(rows) {
  if (!rows.length) return {rank:0,minimum_ratio:0};
  const floor=Math.min(...rows.map(v=>v.sigma_W));
  const terms=rows.map(v=>[(floor/v.sigma_W)**2,Math.cos(v.phase_rad),Math.sin(v.phase_rad)]);
  let W=0,C=0,S=0;
  for (const [w,c,s] of terms) {W+=w; C+=w*c; S+=w*s}
  let a=0,b=0,d=0;
  for (const [w,c,s] of terms) {
    const x=c-C/W,y=s-S/W;
    a+=w*x*x; b+=w*x*y; d+=w*y*y;
  }
  const major=(a+d+Math.hypot(a-d,2*b))/2;
  const minor=major?Math.max(0,(a*d-b*b)/major):0;
  const rank=Math.min(rows.length,1+Number(major>1e-12*W)+Number(minor>1e-12*W));
  return {rank,minimum_ratio:rank===3?Math.sqrt(minor/W):0};
}

module.exports=function shellphase({source,kind,image,reference,core_radii_nm:radii,
    observations,gain_sigma=0}) {
  const shape=image?.detector?.shape,sphere=image?.sphere;
  if (!named(source)||!["synthetic","measured"].includes(kind)||!sphere||
      sphere.core_radius_nm!==undefined||sphere.diameter_cells!==undefined||
      shape?.[0]!==1||shape?.[1]!==1||!Array.isArray(radii)||radii.length<3||
      radii.length>201||!radii.every((r,i)=>positive(r)&&r<sphere.radius_nm&&(!i||r>radii[i-1]))||
      !Number.isFinite(gain_sigma)||gain_sigma<0||!Array.isArray(observations)||
      observations.length>512||radii.length*image.x_m?.length*image.y_m?.length*
        (image.intervals??16)>2e6)
    throw Error("expected single-pixel image, bounded radius grid and calibrated powers");
  const ids=new Set(),excluded=[],rows=[];
  for (const row of observations) {
    if (!named(row.id)||ids.has(row.id.trim())||!["fit","holdout"].includes(row.split))
      throw Error("distinct observation IDs and explicit fit/holdout splits required");
    ids.add(row.id.trim());
    if (row.phase_rad===null||row.power_W===null) {
      excluded.push({id:row.id,split:row.split,missing_phase:row.phase_rad===null,
        missing_reading:row.power_W===null});
      continue;
    }
    if (!Number.isFinite(row.phase_rad)||!Number.isFinite(row.power_W)||!positive(row.sigma_W))
      throw Error("expected phase_rad, power_W and independent positive sigma_W");
    rows.push(row);
  }
  const fit=rows.filter(v=>v.split==="fit"),coverage=phaseCoverage(fit);
  const metadata={source,kind,image_source:image.source,reference_source:reference?.source,
    gain_sigma,excluded,coverage,fit_count:fit.length,holdout_count:rows.length-fit.length};
  if (coverage.rank<3) return {...metadata,status:"phase_unresolved"};
  if (!metadata.holdout_count) return {...metadata,status:"no_holdout"};

  function predict(core_radius_nm) {
    const result=shellimage({...image,sphere:{...sphere,core_radius_nm}});
    if (result.status==="source_unresolved") return {failure:result.optical.warnings};
    const signal={...image,task:"sampled",wavelength_nm:sphere.wavelength_nm,
      background_n:sphere.background_n,field_sqrt_W_per_m:result.field_sqrt_W_per_m};
    const exposure=interferogram({image:signal,reference,phase_rad:rows.map(v=>v.phase_rad)});
    if (exposure.status!=="covered") return {failure:["incomplete_pixel"]};
    const powers=exposure.frames.map(v=>v.active_W);
    // y = (1 + gain_sigma * pull) P + noise. Penalize the common pull
    // once for all fit frames. Holdouts cannot affect this estimate.
    let num=0,den=1;
    rows.forEach(({power_W:y,sigma_W:s,split},i)=>{
      if (split!=="fit") return;
      const u=gain_sigma*powers[i]/s;
      num+=u*((y-powers[i])/s);
      den+=u*u;
    });
    const pull=num/den, gain=1+gain_sigma*pull;
    let chi2=pull*pull,fixed_gain_chi2=0;
    rows.forEach(({power_W:y,sigma_W:s,split},i)=>{
      if (split!=="fit") return;
      chi2+=((y-gain*powers[i])/s)**2;
      fixed_gain_chi2+=((y-powers[i])/s)**2;
    });
    if (!positive(gain)||![pull,chi2,fixed_gain_chi2].every(Number.isFinite))
      return {failure:["invalid_gain_or_residual"]};
    const pixel=exposure.pixels[0][0];
    return {core_radius_nm,gain,gain_pull:pull,chi2,fixed_gain_chi2,powers,pixel,
      diagnostics:{image:result.diagnostics,interference:exposure.diagnostics,
        collected_W:result.collected_W,selected_W:result.selected_W}};
  }
  const profile=[];
  let best,fixed;
  for (const radius of radii) {
    const candidate=predict(radius);
    if (candidate.failure) return {...metadata,status:"model_unresolved",
      core_radius_nm:radius,warnings:candidate.failure};
    const {core_radius_nm,gain,gain_pull,chi2,fixed_gain_chi2}=candidate;
    profile.push({core_radius_nm,gain,gain_pull,chi2,fixed_gain_chi2});
    if (!best||chi2<best.chi2) best=candidate;
    if (!fixed||fixed_gain_chi2<fixed.fixed_gain_chi2) fixed=candidate;
  }
  if (best.pixel.peak_phase_rad===null)
    return {...metadata,status:"modulation_unresolved",profile,pixel:best.pixel};
  const near=profile.filter(p=>p.chi2-best.chi2<=1).map(p=>p.core_radius_nm);
  const boundary=[radii[0],radii[radii.length-1]].includes(best.core_radius_nm);
  let holdout_chi2=0;
  const frames=rows.map((row,i)=>{
    const predicted_W=best.gain*best.powers[i];
    const residual_W=row.power_W-predicted_W,z=residual_W/row.sigma_W;
    if (row.split==="holdout") holdout_chi2+=z*z;
    return {...row,physical_W:best.powers[i],predicted_W,residual_W,z};
  });
  if (!Number.isFinite(holdout_chi2)) throw Error("nonfinite holdout error");
  return {...metadata,status:near.length>1?"ambiguous":boundary?"boundary":"grid_minimum",
    best_core_radius_nm:best.core_radius_nm,fixed_gain_radius_nm:fixed.core_radius_nm,
    within_one_chi2_nm:near,boundary,gain:best.gain,fit_chi2:best.chi2,holdout_chi2,
    frames,profile,pixel:best.pixel,diagnostics:best.diagnostics};
};

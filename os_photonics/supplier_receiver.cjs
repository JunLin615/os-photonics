"use strict";
const scale = require("./receiver_scale.cjs");
const beam = require("./beam.cjs");
const {checkBand,grade} = require("./coating_batch.cjs");
const {key,prepare,assess} = require("./coating_detector.cjs");

function joint(states) {
  return states.includes("fail") ? "fail" : states.includes("unresolved") ? "unresolved" : "pass";
}

module.exports = function receiver({source,spectrum,bands,source_scale}) {
  scale.validate(source_scale);
  if (spectrum?.passive_bounds!==true || spectrum.comparison!==undefined ||
      !Array.isArray(bands) || !bands.length || new Set(bands.map(b=>b.id)).size!==bands.length)
    throw new RangeError("supply passive spectrum without comparison and distinct bands");

  if (spectrum.resolved_outputs!==undefined && typeof spectrum.resolved_outputs!=="boolean")
    throw new RangeError("expected boolean resolved_outputs");
  const resolve=spectrum.resolved_outputs ? require("./converted_power.cjs")({spectrum,source}) : null;
  const reports=bands.map(band=>{
    checkBand(band);
    const {id,detector,quantity,min,max,rays,uncovered_W=0}=band;
    if (typeof id!=="string" || !id.trim() || !detector || !rays.length ||
        rays.some(r=>r.site!==undefined || r.coherence!==undefined))
      throw new RangeError("expected named detector band with sampled rays on one specimen");
    const index=prepare(band), cap=detector.missing_max_A_per_W;
    const {samples,bounds,optical}=resolve ? resolve(band,index) :
      diagonal(spectrum,source,rays,index,cap,quantity);
    const incident_W=optical.incident_W+uncovered_W;
    if (!Number.isFinite(incident_W)) throw new RangeError("power overflow");
    const power_W=[bounds("optical")[0],bounds("optical")[1]+uncovered_W];
    const fraction=power_W.map(x=>Math.min(1,x/incident_W));
    const missing_W=[bounds("missing")[0],bounds("missing")[1]+uncovered_W];
    const hi=missing_W[1]>0 && cap===undefined ? null : bounds("high")[1]+uncovered_W*(cap??0);
    const reading=assess(detector,bounds("low")[0],hi,grade,{samples,missing_W});
    const power_status=min===undefined && max===undefined ? "ungraded" : grade(...fraction,min,max);
    return {id,quantity,incident_W,uncovered_W,absent_condition_W:optical.uncovered_W,
      power_W,fraction,power_status,detector:reading,status:joint([reading.status,power_status])};
  });
  return {...scale.plan(source_scale,bands,[{id:spectrum.specimen??null,bands:reports}]),
    source,spectrum_source:spectrum.source,kind:spectrum.kind,bands:reports,
    status:joint(reports.map(r=>r.status))};
};

function diagonal(spectrum,source,rays,index,cap,quantity) {
  const samples=[], objectives=rays.map(r=>({...r,band:"optical"}));
  // A nonnegative linear objective on the same passive polygon. Weights
  // for current are incident W times A/W, numerically in A.
  for (const [i,ray] of rays.entries()) {
    const {wavelength_nm:w,angle_deg:a,polarization:p}=ray;
    const states=p==="unpolarized" ? ["s","p"] : [p];
    const incident_W=ray.power_W/states.length;
    for (const polarization of states) {
      const match=index?.get(key(w,a,polarization));
      const q=index ? match?.responsivity_A_per_W : ray.responsivity_A_per_W;
      samples.push({ray:i,polarization,incident_W,row:match?.row??null,
        responsivity_A_per_W:q??null});
      function objective(band,weight) {
        if (weight>0) objectives.push({band,wavelength_nm:w,angle_deg:a,polarization,
          power_W:incident_W*weight});
      }
      if (q===undefined) objective("missing",1);
      objective("low",Array.isArray(q) ? q[0] : q);
      objective("high",Array.isArray(q) ? q[1] : q??cap);
    }
  }
  const result=beam({spectrum,source,rays:objectives,summary:true});
  const field=quantity==="T" ? "transmitted_W" : "reflected_W";
  const bounds=name=>result.bands[name]?.[field]??[0,0];
  const optical=result.bands.optical;
  return {samples,bounds,optical};
}

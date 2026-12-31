"use strict";

const calibrate = require("./calibrate.cjs");
const film = require("./film.cjs");
const backside = require("./backside.cjs");
const response = require("./coating_detector.cjs");
const scale = require("./receiver_scale.cjs");
const register = require("./coating_heat.cjs");
const named = value => typeof value === "string" && value.trim();
function check(ok, message) {
  if (!ok) throw new RangeError(message);
}

function unique(rows, name) {
  check(Array.isArray(rows) && rows.length && rows.every(x => named(x?.id)) &&
    new Set(rows.map(x => x.id)).size === rows.length, "require distinct "+name+" ids");
}

function checkBand({id, rays, uncovered_W=0, quantity, min, max, detector}) {
  const nonnegative=x=>x===undefined || (Number.isFinite(x) && x>=0);
  if (detector!==undefined) {
    check(named(detector?.source) && [detector.min_A,detector.max_A,detector.missing_max_A_per_W]
      .every(nonnegative) && !(detector.min_A>detector.max_A),
      "invalid detector calibration or current limits in "+id);
  }
  check(["R","T"].includes(quantity) && (min !== undefined || max !== undefined ||
    detector?.min_A!==undefined || detector?.max_A!==undefined || detector?.saturation_A!==undefined ||
    detector?.holdout!==undefined) &&
    [min,max].every(x => x === undefined || (Number.isFinite(x) && x >= 0 && x <= 1)) &&
    !(min > max), "expected power fraction or detector limits for "+id);
  check(Number.isFinite(uncovered_W) && uncovered_W >= 0 && Array.isArray(rays) &&
    (rays.length || uncovered_W > 0), "require incident power for "+id);
  for (const {wavelength_nm, angle_deg, polarization, power_W, responsivity_A_per_W:q} of rays) {
    check(q===undefined || (detector!==undefined && nonnegative(q)),
      "ray responsivity requires a detector and nonnegative A/W in "+id);
    check(Number.isFinite(wavelength_nm) && wavelength_nm > 0 &&
      Number.isFinite(angle_deg) && Math.abs(angle_deg) < 90 &&
      ["s","p","unpolarized"].includes(polarization) &&
      Number.isFinite(power_W) && power_W > 0, "invalid ray in "+id);
  }
}

function grade(lo,hi,min=0,max=Infinity) {
  if (lo>max || (hi!==null && hi<min)) return "fail";
  if (lo>=min && (max===Infinity || (hi!==null && hi<=max))) return "pass";
  return "unresolved";
}

function evaluate(sites, {id, quantity, min, max, rays, uncovered_W=0, detector}, index, heating) {
  const meter=detector && response.accumulate(detector,index);
  let incident_W = uncovered_W, reflected_W = 0, transmitted_W = 0;
  for (const [i,ray] of rays.entries()) {
    const stack=sites.get(ray.site);
    const finite = stack.substrate_thickness_nm !== undefined;
    check(finite || ["back_layers","coherence","alpha_power_m_inv","exit_n"]
      .every(key => stack[key] === undefined), "rear optics require a finite substrate");
    const run = finite ? backside : film;
    const {wavelength_nm, angle_deg, coherence=stack.coherence, power_W} = ray;
    check(finite || coherence === undefined, "ray coherence requires a finite substrate");
    const states = ray.polarization === "unpolarized" ? ["s","p"] : [ray.polarization];
    incident_W += power_W;
    check(Number.isFinite(incident_W), "incident power overflow in "+id);
    for (const polarization of states) {
      const result = run({...stack,wavelength_nm,angle_deg,coherence,polarization,
        ...(finite && heating ? {layer_absorption:true} : {})});
      check(Math.abs(result.balance_error) < 1e-9 && result.A >= -1e-12 &&
        result.R >= 0 && result.T >= 0 && result.R <= 1+1e-12 && result.T <= 1+1e-12, "unresolved power balance in "+id);
      heating?.add(ray.site,result,power_W/states.length);
      if (detector) {
        const output=Math.min(result[quantity],1)*power_W/states.length;
        meter.add(ray,i,polarization,output);
      }
      reflected_W += Math.min(result.R,1)*power_W/states.length;
      transmitted_W += Math.min(result.T,1)*power_W/states.length;
    }
  }
  const watts = quantity === "T" ? transmitted_W : reflected_W;
  const lower = Math.min(1,watts/incident_W);
  const upper = Math.min(1,(watts+uncovered_W)/incident_W);
  const power_status=min===undefined && max===undefined ? "ungraded" : grade(lower,upper,min,max);
  let status=power_status==="ungraded" ? "pass" : power_status, readout;
  if (detector) {
    const result=meter.report(uncovered_W,grade);
    const current_status=result.status;
    if (current_status==="fail" || (current_status==="unresolved" && status==="pass"))
      status=current_status;
    readout={power_status,detector:result};
  }
  const thermal=heating?.report(reflected_W,transmitted_W,uncovered_W);
  return {...readout,...thermal,id, incident_W, uncovered_W, known_R_W:reflected_W, known_T_W:transmitted_W,
    quantity, power_W:[watts, watts+uncovered_W], fraction:[lower,upper], status};
}

module.exports = function coatingBatch({source, candidates, calibration, bands,
                                       max_fit_chi2, max_holdout_chi2, source_scale, heat_frame}) {
  scale.validate(source_scale);
  check(named(source), "require coating and illumination source");
  unique(candidates, "candidate");
  unique(bands, "band");
  bands.forEach(checkBand);
  const tables=bands.map(response.prepare);
  check(calibration && calibration.candidates === undefined &&
    (calibration.task === undefined || calibration.task === "calibrate"),
    "supply calibration settings and top-level named candidates");
  for (const value of [max_fit_chi2,max_holdout_chi2])
    check(value === undefined || (Number.isFinite(value) && value >= 0),
      "expected nonnegative chi-square limits");

  // The observation split alone determines membership. System requirements
  // and validation limits are evaluated only after the retained set is fixed.
  const individual=candidates.some(c=>c.site_map!==undefined);
  if (individual) check(calibration.site_map===undefined && candidates.every(c=>c.site_map),
    "provide either one shared map or a map for each candidate");
  const registered=candidates.map(c=>require('./coating_sites.cjs')(c.stack,
    individual ? c.site_map : calibration.site_map));
  if (individual) {
    const points=candidates[0].site_map.points;
    const frame=new Map(points.map(p=>[p.id,p]));
    for (const {site_map} of candidates) {
      check(site_map.points.length===frame.size && site_map.points.every(p=>
        frame.get(p.id)?.x_mm===p.x_mm && frame.get(p.id).y_mm===p.y_mm),
        "candidate site ids and surface coordinates must agree");
    }
  }
  const exposure=register(heat_frame, individual ? candidates[0].site_map : calibration.site_map);
  const fitted = calibrate({...calibration, candidates:candidates.map(c => c.stack)},registered);
  const candidate_ids=candidates.map(x=>x.id);
  const retained=new Set(fitted.retained);
  const exclusions=[
    ...fitted.rejected.map(r=>({...r,id:candidate_ids[r.index],reason:"process"})),
    ...fitted.scores.filter(s=>!retained.has(s.index)).map(s=>({
      id:candidate_ids[s.index],index:s.index,reason:"fit",fit_chi2:s.fit_chi2
    }))
  ].sort((a,b)=>a.index-b.index);
  if (!retained.size) return {...scale.plan(source_scale,bands,[]),source,status:"process_rejected",candidate_ids,exclusions,
    pass:[],fail:[],unresolved:[],products:[],ranges:[],calibration:fitted};
  const scores = new Map(fitted.scores.map(score => [score.index,score]));
  const products = fitted.retained.map(index => {
    const {id,stack} = candidates[index];
    const score = scores.get(index);
    const sites=registered[index];
    const limits = bands.map((b,j) => evaluate(sites,b,tables[j],exposure?.(id,b.id)));
    const failed = limits.filter(b => b.status === "fail").map(b => b.id);
    const unknown = limits.filter(b => b.status === "unresolved").map(b => b.id);
    const status = failed.length ? "fail" : unknown.length ? "unresolved" : "pass";
    function grade(value, limit) {
      if (value === null) return "missing";
      if (limit === undefined) return "ungraded";
      return value <= limit ? "pass" : "fail";
    }
    const fit = grade(score.fit_chi2, max_fit_chi2);
    const holdout = grade(score.holdout_chi2, max_holdout_chi2);
    const model = {...stack,task:stack.substrate_thickness_nm === undefined ? "film" : "backside"};
    const site_models=Array.from(sites.models,([site,local])=>({site,model:{...local,task:model.task}}));
    return {id,index,fit,holdout,status,failed,unknown,bands:limits,model,
      ...(site_models.length ? {site_models} : {})};
  });
  const ids = status => products.filter(x => x.status === status).map(x => x.id);
  const pass = ids("pass"), fail = ids("fail"), unresolved = ids("unresolved");
  const status = pass.length === products.length ? "all_pass" :
    fail.length === products.length ? "none_pass" :
    unresolved.length ? "unresolved" : "mixed";
  const ranges = bands.map(({id,quantity}, j) => {
    const lower = products.reduce((a,b) => b.bands[j].fraction[0] < a.bands[j].fraction[0] ? b : a);
    const upper = products.reduce((a,b) => b.bands[j].fraction[1] > a.bands[j].fraction[1] ? b : a);
    return {id,quantity,fraction:[lower.bands[j].fraction[0],upper.bands[j].fraction[1]],
      endpoints:[lower.id,upper.id]};
  });
  return {...scale.plan(source_scale,bands,products),source,status,pass,fail,unresolved,ranges,products,
    candidate_ids,exclusions,calibration:fitted};
};

module.exports.checkBand=checkBand;
module.exports.grade=grade;

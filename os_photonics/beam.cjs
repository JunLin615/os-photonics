"use strict";

const {lookup} = require("./response.cjs");
const film = require("./film.cjs");

function check(ok, msg) {
  if (!ok) throw new RangeError(msg);
}

// Reusing a recorded coefficient across rays reuses its error as well.
// Across distinct rows optionally separate common signed error components
// (one per unit-variance latent variable) from independent residuals.
function uncertainty(weights,key,missing_W) {
  const shared = new Map();
  let independent = 0, residual = 0, upper = 0, no_sigma_W = 0, count = 0;
  for (const [row,power] of weights) {
    if (row[key]==null) continue;
    const sigma = row["sigma_"+key];
    const components = row["shared_"+key] ?? {};
    check(typeof components==="object" && !Array.isArray(components),"invalid error components");
    if (sigma==null) {
      check(!Object.keys(components).length,"shared errors require a total sigma");
      no_sigma_W += power;
      continue;
    }
    check(Number.isFinite(sigma) && sigma>=0, "invalid power uncertainty");
    let common = 0;
    for (const [name,coefficient] of Object.entries(components)) {
      check(name.trim() && Number.isFinite(coefficient), "invalid shared error");
      common = Math.hypot(common,coefficient);
      shared.set(name,(shared.get(name)??0)+power*coefficient);
    }
    check(common<=sigma*(1+1e-12), "shared errors exceed row uncertainty");
    const ratio = sigma>0 ? common/sigma : 0;
    residual = Math.hypot(residual,power*sigma*Math.sqrt(Math.max(0,1-ratio*ratio)));
    independent = Math.hypot(independent,power*sigma);
    upper += power*sigma;
    count++;
  }
  const complete = missing_W===0 && no_sigma_W===0;
  let combined = residual;
  for (const c of shared.values()) combined = Math.hypot(combined,c);
  return {rows_with_sigma:count,no_sigma_W,missing_W,complete,
    sigma_W:complete ? combined : null,
    independent_rows_W:complete ? independent : null,
    arbitrary_correlation_upper_W:complete ? upper : null};
}

// Incoherent quadrature over user-supplied incident power samples.
// Measured power responses are used only at the recorded conditions.
function beam({stack, spectrum, rays, source, summary=false}) {
  check(typeof source==="string" && source.trim(), "missing illumination source");
  check(Boolean(stack)!==Boolean(spectrum), "choose stack or spectrum");
  check(Array.isArray(rays) && rays.length, "empty beam");
  if (spectrum) {
    check(["measured","synthetic","fitted","calculated"].includes(spectrum.kind)
      && typeof spectrum.source==="string" && spectrum.source.trim()
      && Array.isArray(spectrum.rows), "missing spectral provenance");
  }
  if(spectrum?.passive_bounds===true)return require('./supplier.cjs')({spectrum,rays,source,summary})
  const bands = new Map(), rowWeights = new Map();
  const points_m = [], power_W = [];
  const samples = rays.map(ray=>{
    const {wavelength_nm:w,angle_deg:a,polarization:p,power_W:P,point_m:x,band} = ray;
    check(Number.isFinite(w) && w>0 && Number.isFinite(a) && Math.abs(a)<90
      && (["s","p"].includes(p) || (spectrum && p==="unpolarized")) && Number.isFinite(P) && P>0
      && typeof band==="string" && band.trim(), "invalid ray");
    if (!bands.has(band)) bands.set(band,{incident_W:0,uncovered_W:0,
      unknown_R_W:0,unknown_T_W:0,max_missing_R_W:0,max_missing_T_W:0,reflected_W:0,transmitted_W:0,absorbed_W:stack ? 0 : null});
    const sum = bands.get(band);
    sum.incident_W += P;
    let result;
    if (stack) {
      check(Array.isArray(x) && x.length===3 && x.every(Number.isFinite),
        "expected point_m in bench coordinates");
      result = film({...stack,wavelength_nm:w,angle_deg:a,polarization:p});
      check(Math.abs(result.balance_error)<1e-9 && result.A>=-1e-12,
        "unresolved power balance");
      const heat = Math.max(0,result.A)*P;
      sum.absorbed_W += heat;
      points_m.push(x);
      power_W.push(heat);
    } else {
      const computed = spectrum.kind==="calculated";
      const rows = computed ? [lookup(spectrum,ray)].filter(Boolean) : spectrum.rows.filter(row=>row.wavelength_nm===w &&
        row.angle_deg===a && row.polarization===p);
      if (!rows.length) {
        sum.uncovered_W += P;
        sum.unknown_T_W += P;
        sum.unknown_R_W += P;
        sum.max_missing_R_W += P;
        sum.max_missing_T_W += P;
        return null;
      }
      const {R=null,T=null,sigma_R=null,sigma_T=null} = rows[0];
      check(rows.length===1 && (R!==null || T!==null)
        && [R,T].every(v=>v===null || (Number.isFinite(v) && v>=0 && v<=1))
        && (R??0)+(T??0)<=1+1e-12, "ambiguous or inconsistent power data");
      if (computed && spectrum.adaptive?.enclose && rows[0].interpolated)
        sum.interpolation_error_W=(sum.interpolation_error_W??0)+P*rows[0].sampling.enclosure.error_bound;
      if (!computed) {
        if (!rowWeights.has(sum)) rowWeights.set(sum,new Map());
        const weights = rowWeights.get(sum);
        weights.set(rows[0],(weights.get(rows[0])??0)+P);
      }
      result = {...(computed ? rows[0] : {}),R,T,sigma_R,sigma_T,r:null,t:null,A:null};
    }
    if (result.R===null) {
      sum.unknown_R_W += P;
      sum.max_missing_R_W += P*(1-result.T);
    }
    else sum.reflected_W += P*result.R;
    if (result.T===null) {
      sum.unknown_T_W += P;
      sum.max_missing_T_W += P*(1-result.R);
    }
    else sum.transmitted_W += P*result.T;
    return summary ? null : result;
  });
  for (const s of bands.values()) {
    if (spectrum && spectrum.kind!=="calculated") {
      const weights = rowWeights.get(s) ?? new Map();
      s.uncertainty = {R:uncertainty(weights,"R",s.unknown_R_W),
        T:uncertainty(weights,"T",s.unknown_T_W)};
    }
    if (spectrum?.kind==="calculated" && spectrum.adaptive?.enclose) {
      const e=s.interpolation_error_W??0;
      s.interpolation_error_W=e;
      const range=(known,missing)=>[Math.max(0,(known-e)/s.incident_W),
        Math.min(1,(known+missing+e)/s.incident_W)];
      s.enclosed_T=range(s.transmitted_W,s.max_missing_T_W);
      s.enclosed_R=range(s.reflected_W,s.max_missing_R_W);
    }
    s.transmission_bounds = [s.transmitted_W/s.incident_W,
      (s.transmitted_W+s.max_missing_T_W)/s.incident_W];
    s.reflection_bounds = [s.reflected_W/s.incident_W,
      (s.reflected_W+s.max_missing_R_W)/s.incident_W];
  }
  const total_W = power_W.reduce((a,b)=>a+b,0);
  const centroid_m = total_W>0 ? [0,1,2].map(j=>points_m.reduce(
    (v,x,i)=>v+x[j]*power_W[i],0)/total_W) : null;
  const balance_error_W = stack ? [...bands.values()].reduce(
    (v,s)=>v+s.incident_W-s.reflected_W-s.transmitted_W,0)-total_W : null;
  return {bands:Object.fromEntries(bands), samples:summary ? null : samples, centroid_m, balance_error_W,
    heat:stack ? {frame:"bench",source,points_m,power_W,total_W} : null};
}

module.exports = beam;

"use strict";

const {lookup} = require("./response.cjs");
const film = require("./film.cjs");

function check(ok, msg) {
  if (!ok) throw new RangeError(msg);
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
  const bands = new Map();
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

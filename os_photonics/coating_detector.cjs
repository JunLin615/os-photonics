"use strict";

function check(ok, message) {
  if (!ok) throw new RangeError(message);
}

const nonnegative = x => Number.isFinite(x) && x >= 0;
const key = (w, a, p) => JSON.stringify([w,a,p]);

// Prepare once per band. Indices refer to the original table, even for unused rows.
function prepare({id, detector, rays}) {
  if (detector === undefined) return;
  const {response_table:table, dark_A=0, saturation_A:sat} = detector;
  check(nonnegative(dark_A) && (sat === undefined || (Number.isFinite(sat) && sat>0)),
    "invalid dark or saturation current in "+id);
  const h=detector.holdout;
  if (h!==undefined) {
    check(["measured","synthetic"].includes(h?.kind) && typeof h.source==="string" &&
      h.source.trim(), "identify independent detector holdout in "+id);
    if (h.saturated===true) {
      check(sat!==undefined && h.raw_A===undefined && h.tolerance_A===undefined,
        "saturated holdout requires a saturation limit and no numeric reading in "+id);
    } else {
      check((h.saturated===false || h.saturated===undefined) && Number.isFinite(h.raw_A) &&
        (sat===undefined || h.raw_A<sat) && nonnegative(h.tolerance_A) &&
        Number.isFinite(Math.abs(h.raw_A)+h.tolerance_A),
        "require unsaturated raw holdout and absolute tolerance in "+id);
    }
  }
  if (table === undefined) return;
  check(["synthetic","measured","simulated","fitted"].includes(table?.kind) &&
    Array.isArray(table.rows), "expected a response table with kind and rows in "+id);
  check(rays.every(ray => ray.responsivity_A_per_W === undefined),
    "choose either a response table or per-ray coefficients in "+id);
  const index = new Map();
  table.rows.forEach(({wavelength_nm:w, angle_deg:a, polarization:p, responsivity_A_per_W:q}, row) => {
    check(Number.isFinite(w) && w>0 && Number.isFinite(a) && Math.abs(a)<90 &&
      ["s","p"].includes(p) && (nonnegative(q) || (Array.isArray(q) &&
        q.length===2 && q.every(nonnegative) && q[0]<=q[1])), "invalid response row "+row+" in "+id);
    const k = key(w,a,p);
    check(!index.has(k), "duplicate response in "+id);
    index.set(k,{row, responsivity_A_per_W:q});
  });
  return index;
}

function accumulate(detector, index) {
  let known_A=0, upper_A=0, unmatched_W=0;
  const samples=[];
  function add(ray, i, polarization, output_W) {
    const {wavelength_nm, angle_deg} = ray;
    const match = index?.get(key(wavelength_nm, angle_deg, polarization));
    const q = index ? match?.responsivity_A_per_W : ray.responsivity_A_per_W;
    const current_A = q === undefined ? null : Array.isArray(q) ?
      q.map(x=>output_W*x) : output_W*q;
    if (current_A === null) unmatched_W+=output_W;
    else {
      known_A+=Array.isArray(current_A) ? current_A[0] : current_A;
      upper_A+=Array.isArray(current_A) ? current_A[1] : current_A;
    }
    if (index) samples.push({ray:i, wavelength_nm, angle_deg, polarization, output_W,
      row:match?.row ?? null, responsivity_A_per_W:q ?? null, current_A});
  }

  function report(uncovered_W, grade) {
    const cap=detector.missing_max_A_per_W;
    const missing_W=unmatched_W+uncovered_W;
    check(Number.isFinite(upper_A), "detector current overflow");
    const hi=missing_W===0 ? upper_A : cap===undefined ? null : upper_A+missing_W*cap;
    check(Number.isFinite(missing_W), "detector power overflow");
    const details={missing_W};
    if (index) Object.assign(details,{kind:detector.response_table.kind, samples, unmatched_W});
    return assess(detector,known_A,hi,grade,details);
  }
  return {add,report};
}

function assess(detector,known_A,hi,grade,details) {
  const {source,min_A,max_A,dark_A=0,saturation_A:sat}=detector;
  const raw_A=[known_A+dark_A,hi===null ? null : hi+dark_A];
  check(raw_A.every(x=>x===null || Number.isFinite(x)),
    "detector power or current overflow");
  const signal_status=min_A===undefined && max_A===undefined ? "ungraded" :
    grade(known_A,hi,min_A,max_A);
  let status=signal_status;
  if (detector.dark_A!==undefined || sat!==undefined || detector.holdout!==undefined) {
    const saturation=sat===undefined ? "ungraded" : raw_A[0]>=sat ? "saturated" :
      raw_A[1]===null || raw_A[1]>=sat ? "possible" : "clear";
    if (saturation==="clear" && status==="ungraded") status="pass";
    if (saturation==="saturated") status="fail";
    if (saturation==="possible" && status!=="fail") status="unresolved";
    Object.assign(details,{dark_A,raw_A,saturation_A:sat??null,saturation,signal_status});
  }
  const h=detector.holdout;
  if (h!==undefined) {
    // A clipped reading supports only a lower bound. Agreement with clipping
    // does not make the exposure usable.
    const clipped=h.saturated===true;
    const reference=clipped ? sat : h.raw_A;
    const delta=raw_A.map(x=>x===null ? null : x-reference);
    check(delta.every(x=>x===null || Number.isFinite(x)), "holdout difference overflow");
    const agreement=clipped ? grade(raw_A[0],raw_A[1],sat) :
      grade(delta[0],delta[1],-h.tolerance_A,h.tolerance_A);
    details.holdout={...h,agreement,...(clipped ? {} : {residual_A:delta})};
    if (clipped || agreement==="fail") status="fail";
    else if (status!=="fail" && (agreement==="unresolved" || status==="ungraded"))
      status=agreement;
  }
  return {source,current_A:[known_A,hi],status,...details};
}

module.exports={prepare,accumulate,assess,key};

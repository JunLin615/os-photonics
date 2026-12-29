"use strict";

const convergence = require("./convergence.cjs");
const bandbound = require('./bandbound.cjs');
const backside = require('./backside.cjs');
const film = require("./film.cjs");
const grating = require("./grating.cjs");
const tm = require("./tm.cjs");

function check(ok, msg) {
  if (!ok) throw new RangeError(msg);
}

function validate(wavelengths) {
  check(Array.isArray(wavelengths) && wavelengths.length>=2 &&
    wavelengths.every((x,i)=>Number.isFinite(x) && x>0 && (!i || x>wavelengths[i-1])),
    "need strictly increasing positive wavelengths");
}

function interpolate(left,right,x) {
  const f = (x-left.wavelength_nm)/(right.wavelength_nm-left.wavelength_nm);
  return {R:left.R*(1-f)+right.R*f,T:left.T*(1-f)+right.T*f};
}

// Angle and polarization are categorical. Do not interpolate across channels.
function lookup(table,ray) {
  const {wavelength_nm:x,angle_deg:a,polarization:p} = ray;
  check(["os-photonics/power/1","os-photonics/power/2","os-photonics/power/3"].includes(table.schema) && table.kind==="calculated"
    && typeof table.source==="string" && table.source.trim(), "invalid response table");
  const rows = table.rows.filter(r=>r.angle_deg===a && r.polarization===p);
  if (!rows.length) return null;
  validate(rows.map(r=>r.wavelength_nm));
  const j = rows.findIndex(r=>r.wavelength_nm>=x);
  if (j<0) return null;
  const qualified = row => table.schema!=="os-photonics/power/3" ||
    row.grid?.status==="sampled_changes_within_limits";
  if (!qualified(rows[j])) return null;
  if (rows[j].wavelength_nm===x) return {R:rows[j].R,T:rows[j].T,interpolated:false};
  if (!j || !qualified(rows[j-1])) return null;
  if (table.schema!=="os-photonics/power/1" && rows[j-1].sampling?.status!=="sampled") return null;
  if (table.adaptive?.enclose) {
    const bound=rows[j-1].sampling?.enclosure?.error_bound;
    if (!Number.isFinite(bound) || bound<0 || !(bound<=table.adaptive.atol)) return null;
  }
  return {...interpolate(rows[j-1],rows[j],x),interpolated:true,
    sampling:rows[j-1].sampling,
    midpoint_error:rows[j-1].midpoint_error};
}

function response({device,wavelengths_nm,channels,source,adaptive,grid}) {
  validate(wavelengths_nm);
  check(["film","backside","grating"].includes(device.task) && typeof source==="string" &&
    source.trim() && Array.isArray(channels) && channels.length, "missing model or channels");
  if (adaptive!==undefined) {
    check(adaptive && Number.isFinite(adaptive.atol) && adaptive.atol>0 &&
      Number.isSafeInteger(adaptive.max_depth) && adaptive.max_depth>=0 &&
      Number.isFinite(adaptive.max_step_nm) && adaptive.max_step_nm>0,
      "provide adaptive atol, max_step_nm and nonnegative integer max_depth");
  }
  if (grid!==undefined) check(grid && adaptive && device.task==="grating",
    "grid requires adaptive grating response");
  const enclose=adaptive?.enclose ?? false;
  check(typeof enclose==="boolean" && (!enclose || (device.task!=="grating" && adaptive.max_depth<=14)),
    "enclose requires a film or backside and depth <= 14");
  if (device.task==="film")
    check(["coherence","back_layers","exit_n","substrate_thickness_nm","alpha_power_m_inv"]
      .every(k=>device[k]===undefined),"Use task backside for a finite substrate");
  const cache = new Map();
  const rows = [], keys = new Set();
  for (const {angle_deg,polarization} of channels) {
    check(Number.isFinite(angle_deg) && ["s","p"].includes(polarization), "unsupported channel");
    const key = [angle_deg,polarization].join("/");
    check(!keys.has(key), "duplicate channel");
    keys.add(key);
    function sample(wavelength_nm) {
      const input = {...device,wavelength_nm,angle_deg,polarization,fields:false};
      if (grid) {
        const id = angle_deg+"/"+wavelength_nm;
        if (!cache.has(id)) {
          const study = convergence({...grid,device:{...device,wavelength_nm,angle_deg}});
          const compact = ({finest:{R,T,A,balance_error},status,reasons,
            fourier_changes,axial_changes,undersampled_layers,unrefined_layers}) => {
            const steps = [...fourier_changes,...axial_changes];
            return {R,T,A,balance_error,grid:{status,reasons,undersampled_layers,unrefined_layers,
              max_power_change:Math.max(...steps.map(s=>s.max_power_change)),
              max_amplitude_change:Math.max(...steps.map(s=>s.max_amplitude_change))}};
          };
          cache.set(id,{s:compact(study.TE),p:compact(study.TM)});
        }
        const row = cache.get(id)[polarization];
        const {R,T,balance_error} = row;
        if (Math.abs(balance_error)>=1e-9 || R<0 || T<0 || R+T>1+1e-12) {
          row.grid.status = "unresolved";
          if (!row.grid.reasons.includes("invalid_power")) row.grid.reasons.push("invalid_power");
        }
        return {wavelength_nm,angle_deg,polarization,...row};
      }
      const {R,T,A,balance_error} = device.task==="film" ? film(input) :
        device.task==="backside" ? backside(input) : (polarization==="s" ? grating : tm)(input);
      check(Math.abs(balance_error)<1e-9 && R>=0 && T>=0 && R+T<=1+1e-12,
        "unresolved power balance");
      return {wavelength_nm,angle_deg,polarization,R,T,A,balance_error};
    }
    const nodes = wavelengths_nm.map(sample);
    function interval(left,right,depth) {
      const width = right.wavelength_nm-left.wavelength_nm;
      function compare(fraction) {
        const x = left.wavelength_nm+width*fraction;
        check(x>left.wavelength_nm && x<right.wavelength_nm, "unresolved wavelength step");
        const actual = sample(x), pred = interpolate(left,right,x);
        return {actual,error:{wavelength_nm:x,...(grid ? {grid:actual.grid} : {}),
          R:Math.abs(actual.R-pred.R),T:Math.abs(actual.T-pred.T)}};
      }
      const mid = compare(0.5);
      if (adaptive) {
        const probes = [compare(0.25).error,mid.error,compare(0.75).error];
        const max_error = Math.max(...probes.flatMap(e=>[e.R,e.T]));
        let enclosure;
        if (enclose) {
          // Split only at material knots. Compare extrema to the chord
          // on each panel rather than to the two global endpoints.
          const panels=bandbound({stack:device,angle_deg,polarization,tolerance:1,
            range_nm:[left.wavelength_nm,right.wavelength_nm]}).intervals;
          let error=0;
          for (const {range_nm,min,max} of panels) for (const w of range_nm) {
            const {T,R}=interpolate(left,right,w);
            error=Math.max(error,T-min,max-T,R-(1-max),1-min-R);
          }
          enclosure={panels:panels.length,error_bound:error};
        }
        const refine = width>adaptive.max_step_nm || max_error>adaptive.atol ||
          (enclose && enclosure.error_bound>adaptive.atol);
        const failed = grid && [left,...probes,right].some(r=>r.grid.status==="unresolved");
        if (!failed && refine && depth<adaptive.max_depth) {
          interval(left,mid.actual,depth+1);
          interval(mid.actual,right,depth+1);
          return;
        }
        left.sampling = {depth,probes,max_error,...(enclose?{enclosure}:{}),status:failed || refine?"unresolved":"sampled"};
      }
      left.midpoint_error = mid.error;
      rows.push(left);
    }
    for (let i=1;i<nodes.length;i++) interval(nodes[i-1],nodes[i],0);
    rows.push(nodes.at(-1));
  }
  return {...(grid ? {grid,unresolved_knots:rows.filter(r=>r.grid.status==="unresolved").length} : {}),
    schema:grid ? "os-photonics/power/3" : adaptive ? "os-photonics/power/2" : "os-photonics/power/1",kind:"calculated",source,device,
    ...(adaptive ? {adaptive, unresolved_intervals:rows.filter(r=>r.sampling?.status==="unresolved").length} : {}),
    convention:"vacuum nm, +z, xz incidence, total normal power fractions, all orders",
    interpolation:"linear in vacuum wavelength, exact angle and polarization",rows};
}

module.exports = response;
module.exports.lookup = lookup;

"use strict";

const film = require("./film.cjs");
function check(valid,message) {
  if (!valid) throw new RangeError(message);
}

const indexAt=require("./materials.cjs").indexAt
// Evaluate n+i k at the target wavelength before interpolating in K.
// Only the bracketing spectra need wavelength coverage.
function sampled(spec,w,t){
  const {source,kind,planes}=spec
  check(typeof source==="string"&&source.trim()&&["measured","synthetic","calculated"].includes(kind)&&
    Array.isArray(planes)&&planes.length>=2&&planes.length<=256&&planes.every((p,i)=>
      Number.isFinite(p.temperature_K)&&p.temperature_K>0&&
      (!i||p.temperature_K>planes[i-1].temperature_K)&&p.material!==undefined),
    "Supply sourced increasing temperature planes")
  const j=planes.findIndex(p=>p.temperature_K>=t)
  check(j>=0&&t>=planes[0].temperature_K,"Outside thermal index coverage")
  const high=planes[j],b=indexAt(high.material,w)
  const low=high.temperature_K===t?high:planes[j-1]
  const f=high===low?0:(t-low.temperature_K)/(high.temperature_K-low.temperature_K)
  const a=high===low?b:indexAt(low.material,w)
  const n=a.map((x,i)=>(1-f)*x+f*b[i])
  return {n,thermal_sample:{source,kind,temperature_K:t,
    bracket_K:[low.temperature_K,high.temperature_K],upper_weight:f}}
}

// Parallel patches. Positive bench z increases the round-trip optical path.
module.exports = function thermo({surface,stack,points_m,reference_K,max_distance_m,
                                  wavelength_nm,angle_deg,polarization}) {
  const {operation,frame,source,covered_indices:ids,uncovered_indices:miss,
    distance_m,projected_m,temperature_K,displacement_m} = surface;
  check(operation==="surface" && frame==="bench" && typeof source==="string" &&
    source.trim(), "expected a bench surface and source");
  check(Number.isFinite(reference_K) && reference_K>0 && Number.isFinite(max_distance_m)
    && max_distance_m>=0 && Number.isFinite(angle_deg), "missing physical controls");
  const n0 = stack.incident_n ?? 1;
  check(Number.isFinite(n0) && n0>0, "use a real constant incident index");
  const count = points_m.length;
  const xyz = x=>Array.isArray(x) && x.length===3 && x.every(Number.isFinite);
  check(count>0 && points_m.every(xyz) && Array.isArray(ids) && Array.isArray(miss)
    && ids.length+miss.length===count && new Set([...ids,...miss]).size===count
    && [...ids,...miss].every(i=>Number.isInteger(i) && i>=0 && i<count),
    "invalid surface coverage");
  check([distance_m,projected_m,temperature_K,displacement_m].every(
    row=>Array.isArray(row) && row.length===ids.length), "inconsistent sampled fields");
  const samples = Array(count).fill(null);
  for (const [j,id] of ids.entries()) {
    const x = projected_m[j], d = displacement_m[j], temp = temperature_K[j];
    check(xyz(x) && xyz(d) && Number.isFinite(temp) && temp>=0, "invalid sampled fields");
    const gap = Math.hypot(...x.map((v,i)=>v-points_m[id][i]));
    check(gap<=max_distance_m && Number.isFinite(distance_m[j]) && distance_m[j]>=0 &&
      distance_m[j]<=max_distance_m && Math.abs(gap-distance_m[j])<=1e-14,
      "projection mismatch or excessive distance");
    const dt = temp-reference_K;
    const layers = stack.layers.map(({n,thickness_nm,dn_dK,expansion_per_K,thermal_index})=>{
      if(thermal_index!==undefined){
        check(n===undefined&&dn_dK===undefined&&Number.isFinite(thickness_nm)&&thickness_nm>=0&&
          Number.isFinite(expansion_per_K)&&1+dt*expansion_per_K>0,
          "Use one index law and a positive expansion factor")
        return {...sampled(thermal_index,wavelength_nm,temp),thickness_nm:thickness_nm*(1+dt*expansion_per_K)}
      }
      check([n,thickness_nm,dn_dK,expansion_per_K].every(Number.isFinite)
        && n>0 && thickness_nm>=0, "supply constant real indices and thermal coefficients");
      return {n:n+dt*dn_dK,thickness_nm:thickness_nm*(1+dt*expansion_per_K)};
    });
    const response = film({...stack,layers,wavelength_nm,angle_deg,polarization});
    const shift = 4*Math.PI*n0*Math.cos(angle_deg*Math.PI/180)*d[2]*1e9/wavelength_nm;
    const [a,b] = response.r, c = Math.cos(shift), s = Math.sin(shift);
    samples[id] = {layers,response,shift_rad:shift,reference_r:[a*c-b*s,a*s+b*c]};
  }
  return {samples,uncovered_indices:miss,source,frame};
};

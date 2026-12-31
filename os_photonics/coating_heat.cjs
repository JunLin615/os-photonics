"use strict";

const {axesCheck} = require("./pupilheat.cjs");
const sum = xs => xs.reduce((a,b)=>a+b,0);

// Site coordinates denote the entrance plane. All dissipation collapses
// to the sampled local column, including finite-plate return paths.
module.exports = function register(frame,map) {
  if (frame===undefined) return;
  const {axes_bench,origin_m,source}=frame;
  axesCheck(axes_bench);
  if (!map || !Array.isArray(origin_m) || origin_m.length!==3 ||
      !origin_m.every(Number.isFinite) || typeof source!=="string" || !source.trim())
    throw new RangeError("heat_frame requires a site map, origin_m and source");
  const positions=new Map(map.points.map(({id,x_mm,y_mm})=>{
    const point=origin_m.map((v,i)=>v+x_mm*1e-3*axes_bench[0][i]+y_mm*1e-3*axes_bench[1][i]);
    if (!point.every(Number.isFinite)) throw new RangeError("site coordinate overflow");
    return [id,point];
  }));
  return function exposure(product,band) {
    const sites=new Map();
    function add(site,result,watts) {
      const front=result.front_layers_A??result.fields.map(f=>f.A);
      const back=result.back_layers_A??[];
      if (!sites.has(site)) sites.set(site,{site,incident_W:0,front_W:front.map(()=>0),
        substrate_W:result.substrate_A===undefined ? null : 0,back_W:back.map(()=>0)});
      const row=sites.get(site);
      function power(fraction) {
        if (!Number.isFinite(fraction) || fraction < -1e-12)
          throw new RangeError("unresolved local heating");
        return Math.max(fraction,0)*watts;
      }
      row.incident_W+=watts;
      front.forEach((v,i)=>row.front_W[i]+=power(v));
      back.forEach((v,i)=>row.back_W[i]+=power(v));
      if (row.substrate_W!==null) row.substrate_W+=power(result.substrate_A);
    }
    function report(reflected_W,transmitted_W,uncovered_W) {
      const columns=Array.from(sites.values());
      const points_m=columns.map(r=>positions.get(r.site));
      const power_W=columns.map(r=>sum(r.front_W)+(r.substrate_W??0)+sum(r.back_W));
      const total_W=sum(power_W);
      const incident_W=sum(columns.map(r=>r.incident_W));
      const balance_error_W=incident_W-reflected_W-transmitted_W-total_W;
      if (!Number.isFinite(balance_error_W) || Math.abs(balance_error_W)>1e-9*incident_W)
        throw new RangeError("unresolved sampled heat balance");
      const known={frame:"bench",source:JSON.stringify([source,product,band]),points_m,power_W,total_W};
      return {columns,balance_error_W,heat:uncovered_W===0 ? known : null,
        ...(uncovered_W>0 ? {known_heat:known} : {})};
    }
    return {add,report};
  };
};

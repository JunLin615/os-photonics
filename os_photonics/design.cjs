"use strict";

const label = require("./materials.cjs").label;
const film = require("./film.cjs");
const named = s=>typeof s==="string" && s.trim().length>0;
const required = (ok,message)=>{ if (!ok) throw new RangeError(message); };

// The user selects both the objective weights and the finite scenario set.
// Limits apply to every tested scenario, including the nominal stack.
module.exports = function design({candidates,targets,scenarios=[],allowed_materials,source,
                                         export_cases=false}) {
  required(typeof export_cases==="boolean","expected boolean export_cases");
  const products = [];
  required(named(source) && Array.isArray(candidates) && candidates.length &&
    Array.isArray(targets) && targets.length && Array.isArray(scenarios),"missing design inputs");
  const unique = rows=>rows.every(r=>named(r.id)) && new Set(rows.map(r=>r.id)).size===rows.length;
  const conditions = [{id:"nominal",relative:0},...scenarios];
  required(unique(candidates) && unique(targets) && unique(conditions),"duplicate or missing id");
  if (allowed_materials!==undefined)
    required(Array.isArray(allowed_materials) && allowed_materials.length &&
      allowed_materials.every(named),"invalid material list");
  for (const {quantity,direction,limit,weight,samples,reduction} of targets) {
    required(["R","T","A"].includes(quantity) && ["min","max"].includes(direction) &&
      Number.isFinite(limit) && limit>=0 && limit<=1 && Number.isFinite(weight) && weight>0 &&
      ["mean","worst"].includes(reduction) && Array.isArray(samples) && samples.length &&
      samples.every(s=>Number.isFinite(s.weight) && s.weight>0 && Number.isFinite(s.angle_deg)),
      "invalid target or quadrature weights");
  }

  const evaluated = candidates.map(({id,stack})=>{
    required(Array.isArray(stack.layers),"candidate needs ordered layers");
    const plate=stack.substrate_thickness_nm!==undefined;
    required(plate || ['back_layers','exit_n','coherence','alpha_power_m_inv'].every(k=>stack[k]===undefined),
      "rear parameters require substrate_thickness_nm");
    const all=stack.layers.concat(stack.back_layers??[]);
    const evaluate=plate ? require('./backside.cjs') : film;
    let prepared;
    const cases = conditions.map(({id:condition,relative=0,delta_nm,material_relative={}})=>{
      required(material_relative && typeof material_relative==="object" &&
        !Array.isArray(material_relative) && Object.entries(material_relative).every(([k,x])=>
          named(k) && all.some(layer=>label(layer)===k) && Number.isFinite(x) && x>=-1),
        "expected relative thickness changes for existing material labels");
      required(Number.isFinite(relative) && relative>=-1 && (delta_nm===undefined ||
        (Array.isArray(delta_nm) && delta_nm.length===all.length &&
        delta_nm.every(Number.isFinite))),"invalid thickness variation");
      const violations = [];
      const layers = all.map((l,i)=>{
        const {thickness_nm:d,bounds_nm:b} = l;
        const name=label(l);
        required(Number.isFinite(d) && d>=0 && Array.isArray(b) && b.length===2 &&
          b.every(Number.isFinite) && b[0]>=0 && b[0]<=b[1],"invalid process bounds");
        const drift=Object.prototype.hasOwnProperty.call(material_relative,name) && named(name)
          ? material_relative[name] : 0;
        const thickness_nm = d*(1+relative)*(1+drift)+(delta_nm?.[i]??0);
        required(Number.isFinite(thickness_nm),"nonfinite thickness");
        if (thickness_nm<b[0] || thickness_nm>b[1] ||
          (allowed_materials && !allowed_materials.includes(name))) violations.push(i);
        return {...l,thickness_nm};
      });
      if (violations.length) return {condition,violations,metrics:null};
      // Snapshot before substituting the compiled optical functions.
      const product=export_cases ? {...stack,
        layers:layers.slice(0,stack.layers.length).map(l=>({...l})),
        ...(plate ? {back_layers:layers.slice(stack.layers.length).map(l=>({...l}))} : {})} : null;
      if(!prepared) prepared=require("./materials.cjs").prepareStack(stack);
      const media=prepared.layers.concat(prepared.back_layers??[]);
      layers.forEach((layer,i)=>{ layer.n=media[i].n; });
      const device=plate?{...prepared,layers:layers.slice(0,stack.layers.length),
        back_layers:layers.slice(stack.layers.length)}:{...prepared,layers};
      const metrics = targets.map(({id,quantity,direction,limit,weight,samples,reduction})=>{
        const sign = direction==="max" ? 1 : -1;
        let worst, worst_index, total=0, sum=0;
        samples.forEach(({wavelength_nm,angle_deg,polarization,weight:w,coherence=stack.coherence},index)=>{
          required(plate || coherence===undefined,"sample coherence requires a finite substrate");
          const output = evaluate({...device,wavelength_nm,angle_deg,polarization,coherence});
          required(Math.abs(output.balance_error)<1e-9, "unresolved film balance");
          const x = output[quantity];
          if (!index || (x-worst)*sign<0) {
            worst = x;
            worst_index = index;
          }
          total += w;
          sum += w*x;
        });
        const mean = sum/total;
        const value = reduction==="mean" ? mean : worst;
        const margin = sign*(value-limit);
        return {id,mean,worst,worst_index,margin,weighted_margin:weight*margin};
      });
      if (product) products.push({id:JSON.stringify([id,condition]), design_id:id, condition,
        meets_limits:metrics.every(m=>m.margin>=0), stack:product});
      return {condition,violations,metrics};
    });
    const valid = cases.every(c=>c.metrics!==null);
    let binding = null;
    if (valid) for (const c of cases) for (const m of c.metrics) {
      if (!binding || m.weighted_margin<binding.score)
        binding = {condition:c.condition,target:m.id,score:m.weighted_margin};
    }
    return {id,cases,binding,process_compatible:valid,meets_limits:valid && binding.score>=0};
  });
  const ranked = evaluated.filter(c=>c.process_compatible)
    .sort((a,b)=>b.binding.score-a.binding.score).map(c=>c.id);
  return {evaluated,ranked,...(export_cases ? {products} : {}),feasible:ranked.filter(id=>evaluated.find(c=>c.id===id).meets_limits)};
};

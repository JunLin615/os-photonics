"use strict";

// All incident ray powers, including uncovered power, scale together.
// The detector dark level stays fixed. Current limits are on net signal.
function validate(range) {
  if (range!==undefined && !(Array.isArray(range) && range.length===2 &&
      range.every(Number.isFinite) && range[0]>0 && range[1]>=range[0]))
    throw new RangeError("expected positive closed source_scale interval");
}

function plan(range, bands, products) {
  if (range===undefined) return {};
  if (!products.length) return {source_scale:{status:"no_products"}};
  const constraints=[];
  for (const product of products) {
    product.bands.forEach((report,i)=>{
      const {id,detector}=bands[i];
      constraints.push({product:product.id,band:id,detector,report});
    });
  }
  function envelope(robust) {
    let [low,high]=range, upper_open=false;
    let lower_limit=null, upper_limit=null;
    for (const {product,band,detector,report} of constraints) {
      const by=limit=>({product,band,limit});
      const empty=limit=>({interval:null,conflict:by(limit)});
      const power=report.power_status??report.status;
      if (power==="fail" || (robust && power==="unresolved")) return empty("fraction");
      if (!detector) continue;
      const [lo,hi]=report.detector.current_A;
      const {min_A=0,max_A,saturation_A,dark_A=0}=detector;
      const ceiling=saturation_A===undefined ? undefined : saturation_A-dark_A;
      if (ceiling!==undefined && min_A>=ceiling) return empty("min_A_vs_saturation");
      // Existence for a single reading uses the opposite current endpoints.
      const lowerSignal=robust ? lo : hi;
      const upperSignal=robust ? hi : lo;
      if (min_A>0 && lowerSignal!==null) {
        if (lowerSignal===0) return empty("min_A");
        const edge=min_A/lowerSignal;
        if (edge>high || (edge===high && upper_open)) return empty("min_A");
        if (edge>low) {low=edge;lower_limit=by("min_A");}
      }
      for (const [limit,value,open] of [["max_A",max_A,false],["saturation_A",ceiling,true]]) {
        if (value===undefined || upperSignal===0) continue;
        if (upperSignal===null) return empty(limit);
        const edge=value/upperSignal;
        if (edge<low || (edge===low && open)) return empty(limit);
        if (edge<high || (edge===high && open)) {
          high=edge;
          upper_open=open;
          upper_limit=by(limit);
        }
      }
    }
    return {interval:[low,high],upper_open,lower_limit,upper_limit};
  }
  const guaranteed=envelope(true), outer=envelope(false);
  const status=guaranteed.interval ? "guaranteed" : outer.interval ? "unresolved" : "infeasible";
  return {source_scale:{status,guaranteed,outer}};
}

module.exports={validate,plan};

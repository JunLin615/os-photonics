"use strict";

const {key}=require("./coating_detector.cjs");
const outputs=["s","p"];
const fields=["R_s","R_p","T_s","T_p"];
const named=x=>typeof x==="string" && x.trim();

module.exports=function converted({spectrum,source}) {
  if (!named(source) || !named(spectrum.source) ||
      !["synthetic","measured","fitted"].includes(spectrum.kind) ||
      !Array.isArray(spectrum.rows) || !spectrum.rows.length || spectrum.common_scale!==undefined)
    throw new RangeError("expected sourced output powers without common scale");
  const rows=new Map();
  spectrum.rows.forEach((r,row)=>{
    const {wavelength_nm:w,angle_deg:a,polarization:p}=r;
    const k=key(w,a,p);
    if (!Number.isFinite(w) || w<=0 || !Number.isFinite(a) || Math.abs(a)>=90 ||
        !outputs.includes(p) || rows.has(k) || r.R!==undefined || r.T!==undefined ||
        !fields.some(f=>r[f]!==undefined))
      throw new RangeError("require distinct resolved s or p inputs without total R or T");
    let floor=0;
    for (const field of fields) {
      const pair=r[field];
      if (pair===undefined) continue;
      if (!Array.isArray(pair) || pair.length!==2 || !pair.every(Number.isFinite) ||
          pair[0]<0 || pair[1]>1 || pair[0]>pair[1])
        throw new RangeError("expected ordered output power fraction bounds in [0,1]");
      floor+=pair[0];
    }
    if (floor>1+1e-12) throw new RangeError("resolved outputs exceed incident power");
    rows.set(k,{r,row,available:Math.max(0,1-floor)});
  });

  return function evaluate({quantity,rays,detector},index) {
    const cells=new Map(), samples=[];
    let absent=0, incident=0;
    for (const [i,ray] of rays.entries()) {
      const {wavelength_nm:w,angle_deg:a,polarization:p}=ray;
      const states=p==="unpolarized" ? outputs : [p];
      const P=ray.power_W/states.length;
      incident+=ray.power_W;
      for (const input of states) {
        const k=key(w,a,input), data=rows.get(k);
        if (!data) absent+=P;
        if (!cells.has(k)) cells.set(k,{available:data?.available??1,
          channels:outputs.map(out=>({range:data?.r[quantity+"_"+out]??[0,1],
            optical:0,missing:0,low:0,high:0}))});
        const sample={ray:i,input,incident_W:P,spectrum_row:data?.row??null,outputs:[]};
        outputs.forEach((out,j)=>{
          const match=index?.get(key(w,a,out));
          const q=index ? match?.responsivity_A_per_W : ray.responsivity_A_per_W;
          const channel=cells.get(k).channels[j];
          channel.optical+=P;
          if (q===undefined) channel.missing+=P;
          channel.low+=P*(Array.isArray(q) ? q[0] : q??0);
          channel.high+=P*(Array.isArray(q) ? q[1] : q??detector.missing_max_A_per_W??0);
          sample.outputs.push({polarization:out,row:match?.row??null,responsivity_A_per_W:q??null,
            recorded_fraction:data?.r[quantity+"_"+out]??null});
        });
        samples.push(sample);
      }
    }

    // All weights are nonnegative. After reserving every R/T floor,
    // allocate residual passive power to the most valuable output first.
    function bounds(name) {
      let low=0, extra=0;
      for (const {available,channels} of cells.values()) {
        let left=available;
        for (const c of [...channels].sort((a,b)=>b[name]-a[name])) {
          const [a,b]=c.range;
          low+=c[name]*a;
          const increment=Math.min(left,b-a);
          extra+=c[name]*increment;
          left-=increment;
        }
      }
      if (!Number.isFinite(low+extra)) throw new RangeError("output objective overflow");
      return [low,low+extra];
    }
    return {samples,bounds,optical:{incident_W:incident,uncovered_W:absent}};
  };
};

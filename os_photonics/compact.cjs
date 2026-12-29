"use strict";

// Traverse the full numerical result before projection. A nonfinite field
// cannot turn into a successful sweep just because the caller kept R.
function validate(value) {
  if (typeof value==="number" && !Number.isFinite(value)) throw new Error("nonfinite result");
  if (value && typeof value==="object") {
    for (const key in value) if (Object.hasOwn(value,key)) validate(value[key]);
  }
}

module.exports = function compact({request,paths,echo=true,id}, kernels) {
  if (typeof request?.task!=="string" || !Object.hasOwn(kernels,request.task) ||
      !Array.isArray(paths) || !paths.length || typeof echo!=="boolean" ||
      ((id!==undefined || !echo) && !(typeof id==="string" && id.trim())))
    throw new Error("select requires one calculation, paths and a nonempty id if echo is false");
  const result = kernels[request.task]()(request);
  validate(result);
  const selected = paths.map(path=>{
    if (!Array.isArray(path) || !path.length) throw new Error("expected a nonempty result path");
    let value = result;
    for (const key of path) {
      const valid = Array.isArray(value) ? Number.isSafeInteger(key) && key>=0 :
        value!==null && typeof value==="object" && typeof key==="string";
      if (!valid || !Object.hasOwn(value,key) || value[key]===undefined)
        throw new Error("unknown result path "+JSON.stringify(path));
      value = value[key];
    }
    return {path,value};
  });
  const flags = Object.fromEntries(["status","warnings","reason","reasons","balance_error",
    "balance_error_W","balance_error_W_m","unresolved_intervals","unresolved_knots"]
    .filter(k=>Object.hasOwn(result,k)).map(k=>[k,result[k]]));
  return {kind:"selection",task:request.task,id,...(echo ? {input:request} : {}),flags,selected};
};

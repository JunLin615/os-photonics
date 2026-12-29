"use strict";

// A positive exposure average below threshold implies at least one
// below-threshold point in the exposure. Use the earliest possible
// point as the lower bound in increasing scan coordinates.
module.exports = function crossing(q) {
  function check(ok, label) {
    if (!ok) throw Error("crossing: " + label);
  }
  const finite = Number.isFinite;
  const {level, axis, source, sync_s, error_K, error_T} = q;
  check(typeof source === "string" && source.trim(), "source");
  check(["command_K","sample_K"].includes(axis), "axis");
  check(finite(level) && level>0 && level<1, "level");
  check([sync_s,error_K,error_T].every(x=>finite(x)&&x>=0), "uncertainties");
  function bound(path, sign) {
    const {thermometry, exposures} = path || {};
    check([thermometry,exposures].every(a=>Array.isArray(a)&&a.length>=2), "records");
    function pair(row,n) {
      check(Array.isArray(row)&&row.length===n&&row.every(finite), "record shape");
    }
    let last=-Infinity, lower=-Infinity;
    for (const row of thermometry) {
      pair(row,2);
      const [t,x]=row;
      check(t>last && x>error_K && finite(x+error_K), "temperature/time");
      last=t;
      lower=Math.max(lower, sign*x-error_K);
      check(lower<=sign*x+error_K,"inconsistent temperature direction");
    }
    let lo=-Infinity, hi=Infinity, first=-Infinity, end=-Infinity;
    let below=null, above=null, certain=-Infinity;
    for (const row of exposures) {
      pair(row,3);
      const [a,b,y]=row;
      check(a<=b && a>=end && a>first && y>=0 && y<=1, "ordered disjoint exposures");
      first=a; end=b;
      certain=Math.max(certain,sign*y-error_T);
      check(certain<=sign*y+error_T,"inconsistent optical direction");
      if (sign*y+error_T<sign*level) {
        lo=a-sync_s;
        below=row;
      }
      if (sign*y-error_T>sign*level && !above) {
        hi=b+sync_s;
        above=row;
      }
    }
    if (!below||!above) return {status:"threshold_uncovered"};
    let left=-Infinity,right=Infinity;
    for (const [t,x] of thermometry) {
      if (t<=lo) left=Math.max(left,sign*x-error_K);
      if (t>=hi) right=Math.min(right,sign*x+error_K);
    }
    if (!finite(left)||!finite(right)) return {status:"time_uncovered"};
    return {status:"bounded", time_s:[lo,hi], below_scan:below, above_scan:above,
            temperature_K:sign>0?[left,right]:[-right,-left]};
  }
  const up=bound(q.up,1), down=bound(q.down,-1);
  const u=up.temperature_K,d=down.temperature_K;
  if (!u||!d) return {source,axis,up,down,status:"uncovered"};
  return {source,axis,up,down,status:"bounded",width_K:[u[0]-d[1],u[1]-d[0]]};
};

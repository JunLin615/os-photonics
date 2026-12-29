"use strict";

// An ideal circular collection cone in one homogeneous exterior medium.
module.exports = function collect({device,side,axis,na,power_W}) {
  const solvers = {grating:"./grating.cjs",tm:"./tm.cjs",lattice:"./lattice.cjs"};
  if (!Object.hasOwn(solvers,device.task) || !["reflection","transmission"].includes(side))
    throw Error("select grating, tm or lattice and a collection side");
  const front = side==="reflection", sign = front ? -1 : 1;
  const {incident_n:n0=1,substrate_n:ns=1,angle_deg:theta=0,period_nm:d,wavelength_nm:w} = device;
  const n = front ? n0 : ns;
  if (!(Array.isArray(axis) && axis.length===3 && axis.every(Number.isFinite)
      && sign*axis[2]>0 && Math.abs(Math.hypot(...axis)-1)<1e-12 &&
      Number.isFinite(na) && na>=0 && na<=n && Number.isFinite(power_W) && power_W>0))
    throw Error("invalid collection axis, numerical aperture or incident watts");
  const response = require(solvers[device.task])(device);
  const sx = n0*Math.sin(theta*Math.PI/180);
  // Even uncollected outgoing channels can affect the solved field.
  const available = (response.harmonics+1)*w/d-Math.abs(sx);
  const incomplete = device.task==="lattice"
    ? response.warnings.includes("incomplete_order_coverage")
    : available<=Math.max(n0,ns)+1e-12;
  if (incomplete) throw Error("increase harmonics to cover propagating orders");
  const half_angle = Math.asin(na/n);
  const orders = [];
  let collected_W=0, rejected_W=0;
  for (const order of response.orders) {
    const q = (front ? order.q_front : order.q_back)[0];
    if (!(q>0)) continue;
    const [x,y] = order.kxy_over_k0 ?? [order.kx_over_k0,0];
    const direction = [x/n,y/n,sign*q/n];
    const dot = direction.reduce((s,v,j)=>s+axis[j]*v,0);
    const [u,v,z] = axis, [a,b,c] = direction;
    const separation = Math.atan2(Math.hypot(v*c-z*b,z*a-u*c,u*b-v*a),dot);
    const margin_rad = half_angle-separation;
    const accepted = margin_rad>=-1e-14;
    const watts = power_W*(front ? order.R : order.T);
    orders.push({m:order.m,n:order.n??0,direction,margin_rad,accepted,power_W:watts});
    if (accepted) collected_W+=watts;
    else rejected_W+=watts;
  }
  const outgoing_W = power_W*(front ? response.R : response.T);
  return {side,half_angle_rad:half_angle,orders,collected_W,rejected_W,outgoing_W,
    collection_balance_W:outgoing_W-collected_W-rejected_W,
    device_balance_W:power_W*response.balance_error,harmonics:response.harmonics,
    slices:response.slices,warnings:response.warnings??["refinement_required"]};
};

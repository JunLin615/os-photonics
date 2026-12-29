"use strict";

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
  check(table.schema==="os-photonics/power/1" && table.kind==="calculated"
    && typeof table.source==="string" && table.source.trim(), "invalid response table");
  const rows = table.rows.filter(r=>r.angle_deg===a && r.polarization===p);
  if (!rows.length) return null;
  validate(rows.map(r=>r.wavelength_nm));
  const j = rows.findIndex(r=>r.wavelength_nm>=x);
  if (j<0) return null;
  if (rows[j].wavelength_nm===x) return {R:rows[j].R,T:rows[j].T,interpolated:false};
  if (!j) return null;
  return {...interpolate(rows[j-1],rows[j],x),interpolated:true,
    midpoint_error:rows[j-1].midpoint_error};
}

function response({device,wavelengths_nm,channels,source}) {
  validate(wavelengths_nm);
  check(["film","grating"].includes(device.task) && typeof source==="string" &&
    source.trim() && Array.isArray(channels) && channels.length, "missing model or channels");
  const rows = [], keys = new Set();
  for (const {angle_deg,polarization} of channels) {
    check(Number.isFinite(angle_deg) && ["s","p"].includes(polarization), "unsupported channel");
    const key = [angle_deg,polarization].join("/");
    check(!keys.has(key), "duplicate channel");
    keys.add(key);
    function sample(wavelength_nm) {
      const input = {...device,wavelength_nm,angle_deg,polarization,fields:false};
      const {R,T,A,balance_error} = device.task==="film" ? film(input) :
        (polarization==="s" ? grating : tm)(input);
      check(Math.abs(balance_error)<1e-9 && R>=0 && T>=0 && R+T<=1+1e-12,
        "unresolved power balance");
      return {wavelength_nm,angle_deg,polarization,R,T,A,balance_error};
    }
    const nodes = wavelengths_nm.map(sample);
    for (let i=1;i<nodes.length;i++) {
      const left = nodes[i-1], right = nodes[i];
      const x = (left.wavelength_nm+right.wavelength_nm)/2;
      const actual = sample(x), pred = interpolate(left,right,x);
      left.midpoint_error = {wavelength_nm:x,
        R:Math.abs(actual.R-pred.R),T:Math.abs(actual.T-pred.T)};
    }
    rows.push(...nodes);
  }
  return {schema:"os-photonics/power/1",kind:"calculated",source,device,
    convention:"vacuum nm, +z, xz incidence, total normal power fractions, all orders",
    interpolation:"linear in vacuum wavelength, exact angle and polarization",rows};
}

module.exports = response;
module.exports.lookup = lookup;

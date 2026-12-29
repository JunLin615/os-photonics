'use strict'
const map=require('../os_photonics/volumegrid.cjs')
const q={
  "optical": {
    "device": {
      "task": "voxeliter",
      "wavelength_nm": 532,
      "sphere": {
        "radius_nm": 60,
        "n": [
          1.5,
          0.01
        ],
        "diameter_cells": 3
      }
    },
    "source": "synthetic",
    "focus": {
      "power_W": 0.001,
      "na": 0.8,
      "basis": "radial"
    },
    "origin_m": [
      0,
      0,
      0
    ],
    "axes_bench": [
      [
        1,
        0,
        0
      ],
      [
        0,
        1,
        0
      ],
      [
        0,
        0,
        1
      ]
    ]
  },
  "grid": {
    "frame": "bench",
    "spacing_m": [
      3e-8,
      3e-8,
      3e-8
    ],
    "origin_m": [
      -6e-8,
      -6e-8,
      -6e-8
    ],
    "shape": [
      4,
      4,
      4
    ]
  }
}
const {optical}=q
function check(ok) { if (!ok) throw Error('Focused volume regression') }
const a=map(q)
check(a.status==='mapped' && Math.abs(a.mapped_W/a.solver.focus.absorbed_W-1)<1e-10)
check(Math.abs(a.total_W/5.17346e-7-1)<1e-5)
optical.focus.radial=2
const b=map(q)
check(!b.grid && b.status==='optical_balance_unresolved' && !b.solver.angular_resolved)
optical.irradiance_W_m2=1
let rejected=false
try { map(q) } catch(e) { rejected=/focus alone/.test(e.message) }
check(rejected)

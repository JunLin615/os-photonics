'use strict'
const solve=require('../os_photonics/rectopen.cjs')
const q=require('../os_photonics/examples.cjs').rectopen
function near(x,y,t=1e-9){if(!(Math.abs(x-y)<t))throw Error('Aperture mismatch')}
const a=solve(q),r=a.receive_mode
near(r.incident_W,2*Math.PI)
near(r.cone_limit,a.fine.radiated_W)
near(r.cone_limit+a.fine.R,1)
const b=solve({...q,receive:r.matched})
near(b.receive_mode.incident_W,1)
near(b.receive_mode.guided_W,r.pixel_limit)
const rotated={...q.receive,ex:q.receive.ey,ey:q.receive.ex}
near(solve({...q,receive:rotated}).receive_mode.eta,0)
near(solve({...q,polarization:'Ex',box_nm:[400,750],receive:rotated}).receive_mode.eta,r.eta)
const narrow=solve({...q,receive:{...q.receive,na:.005}}).receive_mode
near(narrow.eta/narrow.cone_limit,1,1e-8)

# Propagating a periodic complex field

Run `node tests/waves.cjs` from the checkout with Node 18 or newer.
For a synthetic three-pixel periodic slit, run this JavaScript from the same directory.

```js
const waves = require('./os_photonics/waves.cjs');
const result = waves({
  wavelength_nm: 600, n: 1, dx_nm: 200, dy_nm: 200, z_nm: 150,
  field: [[[1, 0], [0, 0], [0, 0]]]
});
console.log(result.field, result.diagnostics);
```

The propagated real parts are 2/3, −1/3 and −1/3. The imaginary parts
are all 1/3. The two grazing orders retain their phases while the DC
order advances by π/2.

## Contract

Use a right-handed frame, exp(−iωt), propagation from z = 0 to z_nm ≥ 0
in an infinite uniform, lossless nonmagnetic medium with positive real
index n (default 1). Wavelength is in vacuum. Pitches and distances are
in nm. Row y, column x samples the point (x dx, y dy). Each sample is a
[real, imaginary] pair. Pass one scalar `field` or two tangential electric
field arrays `ex` and `ey` of identical shape in the same amplitude units.
The result uses the same grid and units, returning `field` or `ex`, `ey`,
`ez`. A complex aperture or phase mask can be multiplied into the input
samples. Propagate each coherent field separately before summing mutually
incoherent intensities.

For a forward Fourier series with coefficients normalized by the sample
count, let u and v equal the signed spatial frequencies times λ_medium.
At even-length Nyquist bins choose the negative frequency. Each plane
wave gains exp(i k z w), with k = 2π/λ_medium and w = sqrt(1−u²−v²)
on the positive real or positive imaginary branch. The vector solver
uses Ez = −(u Ex + v Ey)/w. Within |w²| < 10⁻¹⁴, take w = 0 and choose
the undetermined Ez = 0. Reject grazing bins whose combined longitudinal
constraint residual exceeds 10⁻¹² of the input transverse RMS. Near grazing
the reconstruction is ill-conditioned, so vary the period and sampling.

## Reading diagnostics

- `input_transverse_mean_square` and `output_transverse_mean_square` average
  squared amplitudes over the cell, excluding Ez. Evanescent components
  can reduce this measure even in a lossless medium.
- `evanescent_fraction` and `nyquist_fraction` are fractions of the input
  transverse mean square in decaying bins and on either Nyquist line
  respectively. Both are null for a zero input.
- `normalized_forward_flux` sums Re(w) times full squared field amplitudes,
  including Ez in vector mode. For peak phasors in V/m, multiply the vector
  value by n/(2 Z₀) for cell-averaged W/m², where Z₀ is vacuum impedance.
  The scalar value is a relative direction-weighted measure only.
- `undersampled_propagating_disk` flags pitches larger than λ_medium/2.
  A false value cannot exclude aliasing of evanescent content or wraparound.

This is a small-grid reference solver using separable direct DFTs,
O(HW(H+W)) operations, 1–128 samples per axis. A single row means no
y dependence. Periodic replicas are part of the model. For isolated
apertures, increase the zero padding at fixed pitch and compare the same
region. Then decrease pitch at fixed physical width and resample the
source. Retain the input, diagnostics and observed differences alongside
the output. No automatic error bound, material interfaces, back waves
or measurement data are provided.

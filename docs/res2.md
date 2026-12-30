# ReS₂ reflected Mueller data

Data credit: Tomasz J. Antosiewicz, University of Warsaw,
[Zenodo 6205431](https://doi.org/10.5281/zenodo.6205431),
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
Scientific context: B. Munkhbat, P. Wróbel, T. J. Antosiewicz and T. O. Shegai,
[ACS Photonics 9, 2398–2407 (2022)](https://doi.org/10.1021/acsphotonics.2c00433),
[SI](https://doi.org/10.1021/acsphotonics.2c00433.s001), Fig. S7, Table S2.
[Source inspection and SI entries](https://github.com/JunLin615/os-photonics/actions/runs/52697903615).
The raw export includes model columns. The separate f3_dataset files are
fitted dielectric functions. Replaying those tensors on the same spectra
would be an in-sample reproduction.

The [RC2 instrument description](https://www.jawoollam.com/wp-content/uploads/rc2-brochure.pdf)
shows a normalized matrix with a leading 1. For diagonal p,s Jones
reflection, p,s intensities mix only I,Q. The complex p,s correlation
transforms by a single complex scale and mixes only U,V. Thus even with
complex lossy reflection coefficients both cross blocks vanish.
Their combined Frobenius norm is dimensionless and invariant to handedness
sign changes, transpose and permutations within each pair. It is sensitive
to rotations of the reference axes mixing Q and U.

## Offline replay

```sh
python examples/res2.py
# Optional byte comparison, local copy of the public ZIP outside the checkout
python examples/res2.py /path/to/zenodo-dataset.zip
```

The included [small extract](../examples/res2_s5.txt) changes only selection,
column names and whitespace. Use the archive README filename convention:
`zenodo-dataset/ReS2/ReS2-data/1-s5-o1-mm.txt` is CompleteEASE order 1,
sample 5, rotation **index** 1. Table S2 gives profilometry 196 nm,
reference rotations −1.6° and −16.2°, fitted orientations 35.8° and
21.8° and fitted thicknesses 203 and 208 nm respectively in table order.
The text header gives no absolute sample azimuth. Do not turn o1 into 1°
or identify a fitted axis with the stage reading. Fig. S7 describes a
selected flake on Si without identifying it as this exact spot. No oxide
thickness is assumed. No forward fit with a real-index stand-in for Si.

The header lists incidence 30° through 60° in steps of 5°. Keep 30°,
600–604 nm only, columns 2,4,6,8,10,12 (one-based with wavelength first).
These are dimensionless M12,M21,M33,M44,M34,M43. The archive's plot_mm_v1.m
uses even columns for observations and odd columns from 3 for fits.
[All six ReS₂ text headers](https://github.com/JunLin615/os-photonics/actions/runs/52698450603)
have the same six element names. The proprietary SEsnap was not decoded. M11 is absent, so normalization follows the instrument convention
and cannot be independently checked from these six entries.

In the usual I,Q (p−s),U,V basis a diagonal Jones matrix also requires
M12−M21, M33−M44 and M34+M43 all zero. At 600 nm the measured combinations
are +0.001039, +0.000740 and −0.000415. These signed differences are
descriptive. Without instrument uncertainty, calibration and alignment
controls they cannot establish statistical significance or uniquely
identify crystal anisotropy. The six entries cannot supply the eight
cross terms in S7. Never fill them with zeros or infer them from fitted
permittivities. For any future refit, reserve 60° before tuning geometry,
offsets or material parameters.

## A check that needs only the six entries

Write a Jones reflection matrix in the p,s power basis as [[A,B],[C,D]],
and T as the sum of its four squared moduli. Use Q = p intensity minus s
intensity, U and V twice the real and imaginary parts of p times conjugate s.
For a nonzero return normalized by M11 = T/2, call the six entries a,b,c,d,e,f
in file order. The two Euclidean lengths

    co    = norm(a+b, c+d, e−f)/2
    cross = norm(a−b, c−d, e+f)/2

equal (|A|²+|D|²)/T and (|B|²+|C|²)/T for one Jones matrix. Indeed the
first vector after division by two has components (|A|²−|D|², 2 Re(AD*),
−2 Im(AD*))/T. The other uses (|C|²−|B|², 2 Re(BC*), 2 Im(BC*))/T.
Reversing V changes the last signs without changing lengths. For incoherent
mixtures, use return-intensity weights and the triangle inequality to get
**co + cross ≤ 1**. This necessary condition does not need the unreported
cross blocks. Neither length is the cross-block norm.

At 600 nm the excess is 0.000847098. All five reported rows exceed 1.
The map to the two vectors is orthogonal up to a 1/√2 scale, so the sum of
lengths changes by at most the Euclidean norm of a six-entry correction.
At least one entry must therefore change by at least excess/√6, about
0.000346 at 600 nm, larger than nearest rounding to six decimal places.
This lower bound concerns the exported numbers under the stated convention.
It gives no instrument error distribution or attribution. In particular
do **not** read the printed cross value as converted power for these rows.

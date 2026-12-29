# OS Photonics development plan

[Project home](README.md) · [中文开发计划](PLAN.zh-CN.md)

## Goal

A researcher, engineer or general-purpose agent should be able to describe an optical device, solve for its effect on a field, account for manufacturing constraints, compare predictions with measurements and use the resulting device model in an optical system. Each operation should work independently on a local computer without a display or a network connection.

The engine should answer both “What is the reflection phase of this stack?” and “Will this batch work over the angles, wavelengths and polarizations in my instrument?” It supplies reproducible fields, responses and error estimates. The caller chooses design objectives, search strategies and tradeoffs.

## What a dichroic mirror should tell us

Consider a mirror intended to reflect 532 nm excitation light near 45° incidence and transmit signals from 550 to 900 nm. The incoming beam spans a range of angles. An unpolarized spectrum at exactly 45° answers only part of the question.

- **Design.** Given the substrate, incident side, layer order, thicknesses and material dispersion, compute complex reflection and transmission coefficients for s and p polarization over angle and wavelength. Resolve power, phase, internal fields and layer absorption as needed. Explain how the back surface, substrate thickness and coherence affect the prediction.
- **Manufacturing.** Bring in the available materials, optical constants of deposited films, thickness limits, spatial uniformity and variation between runs. Let an agent compare feasible designs, identify influential layers and quantify how fabrication errors affect the finished optic.
- **Measurement.** Compare prediction and observation under matching conditions. Account for differences between a witness sample and the finished part, as well as the measuring instrument's response. Separate fitting data from independent validation data. When several combinations of thickness and refractive index explain the spectrum, retain the plausible range and identify observations that could distinguish them.
- **System use.** Combine the response with the beam's actual spectral, angular and polarization distribution. Report excitation leakage, signal throughput and gaps in coverage. A supplier's measured spectrum alone should be usable within its measured domain. Keep missing phase, angle and polarization information explicit.

The same questions arise for antireflection coatings, high reflectors, beam splitters and narrowband filters. Public examples should use redistributable data. Coating recipes, equipment settings and batch measurements can stay on the customer's machine.

## Physical scope

| Engineering question | Capabilities to develop |
| --- | --- |
| How does a stack change the light? | Isotropic and anisotropic films, absorption, dispersion, polarization coupling, reflection and transmission phase, group delay and group delay dispersion |
| How does a complex field propagate, diffract and focus? | Scalar and vector propagation, near and far fields, apertures, phase structures, coherence conditions and sampling errors |
| Where does the energy go in a grating, metasurface or other microstructure? | Full-wave analysis of periodic cells and finite structures, diffraction orders, near and far fields, polarization conversion and absorption |
| How do modes couple between waveguides and devices? | Eigenmodes, effective indices, port normalization, mode overlap and scattering matrices |

Candidate methods include thin-film transfer and scattering matrices, Berreman formulations, angular spectrum propagation, rigorous coupled-wave analysis (RCWA), finite-difference time-domain (FDTD) methods, frequency-domain solvers and eigenmode methods. Choose methods according to the physics, required accuracy and cost. A fast model may guide a design search while an independent method checks the decisive prediction.

## Architecture and interfaces

**Physical models** describe materials, geometry, sources, boundaries, ports and observables. Exchanging data between methods requires explicit units, coordinate frames, propagation directions, polarization bases, time-harmonic conventions, phase reference planes and power normalization.

**Solvers** may use specialized kernels or existing numerical software. Reuse material evaluations, discretizations and repeated calculations where appropriate. Explain why an approximation applies, which quantities have converged and the cost of improving accuracy.

**Results and measurements** preserve inputs, methods, numerical settings, validity ranges and uncertainty. Keep raw observations, computed quantities and fitted models distinguishable. Another program should be able to consume the device model independently. Reducing a full-wave solution to a table should preserve the approximation error and domain of validity.

**Programmatic access** should support local Python, command-line use and other clients. An agent should be able to discover capabilities, submit one calculation or a batch, read a compact summary and retrieve full fields on demand. Computation should work without a hosted model.

[OS Optics](https://github.com/JunLin615/os-optics) handles system light paths and instrument performance. [OS Optics LC](https://github.com/JunLin615/os-optics-lc) provides liquid-crystal device models. Exchanges of absorbed power, temperature or deformation with [OS Physics](https://github.com/JunLin615/os-physics) need explicit spatial registration and energy units. Each engine can be installed, run and developed independently. Standalone public examples can exercise an exchange while a peer interface is evolving.

## Evidence users can rely on

Another user should be able to reproduce an engineering conclusion from public inputs and distinguish model, discretization, material and measurement errors. Useful comparisons include an analytic single interface for phase and power, a lossless stack for energy conservation, successive refinements for grating orders and a spectrum withheld from fitting for predictive accuracy. Limited measurements should still yield the conclusions the data support, with their limits.

These questions describe the intended product. Teams choose algorithms, backends, interfaces, parallelism and work order as evidence develops. A working example will often expose several further problems. Follow them through until users can independently take a device from a design question to a result they can use in a system.

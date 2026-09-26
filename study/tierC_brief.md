<!-- Tier C brief as given by the experimenter on 2026-09-26 (verbatim). Lives under study/, so no
derivation session can read it. How it maps onto the study harness: study/PAPER_PROMPTS.md, Tier C;
study/PROTOCOL.md §13. -->

# Task: Tier C Build a compact Automatic Differentiation example from MAGRATHEA

## Objective

Develop a small, complete, scientifically meaningful C++ Automatic Differentiation (AD) example based on the open-source **MAGRATHEA planetary interior structure code**.

The example should demonstrate how an existing astrophysical forward model, originally written without parameter sensitivities, can be converted into a differentiable forward model and used in a Bayesian inference pipeline.

The final application should have the form

\[
\boldsymbol{\theta}
\longrightarrow
\text{MAGRATHEA forward model}
\longrightarrow
R_{\rm model}(\boldsymbol{\theta})
\longrightarrow
\log {\cal L}(\boldsymbol{\theta})
\longrightarrow
\nabla_{\boldsymbol{\theta}}\log{\cal L}.
\]

The example should be deliberately small enough to understand as a complete application while retaining the important numerical characteristics of a real astrophysical code: nonlinear equations of state, numerical root finding, adaptive ODE integration, shooting, phase/layer logic, convergence tests, and a scalar statistical objective.

The eventual motivation is to use this as a small analogue of differentiating much larger scientific simulation models such as semi-analytic galaxy-formation codes.

---

# 1. Source project

Use the public repository:

**Huang-CL/Magrathea**

Pin the exact repository commit used for the experiment and record it in the documentation.

MAGRATHEA is an open-source **C++ 1-D planetary interior structure code** released under the **MIT licence**.

The code models fully differentiated, spherically symmetric planets containing up to four layers:

\[
\text{core}
\rightarrow
\text{mantle}
\rightarrow
\text{hydrosphere}
\rightarrow
\text{atmosphere}.
\]

Given the masses of the layers, surface conditions and selected equations of state, MAGRATHEA solves the planetary structure equations and returns quantities including

\[
P(r),\quad
T(r),\quad
\rho(r),\quad
M(r)
\]

and the radii of the layer boundaries and total planet radius.

The scientific forward problem is therefore naturally

\[
(M, f_{\rm core},f_{\rm mantle},f_{\rm water},\ldots)
\longrightarrow
R_{\rm planet}.
\]

Do not reimplement MAGRATHEA from its equations unless strictly necessary. The purpose is to apply AD to a genuine pre-existing scientific C++ application.

---

# 2. Numerical algorithm

The full MAGRATHEA solver uses a **shooting-to-a-fitting-point** technique for the planetary boundary-value problem.

The current implementation uses adaptive **Runge–Kutta–Fehlberg integration**. The layer masses determine compositional boundaries, while phase boundaries may be determined dynamically by pressure-temperature conditions.

The implementation includes:

- nonlinear equations of state;
- density inversion/root solving;
- adaptive ODE integration;
- inward and outward integrations;
- a shooting/fitting iteration;
- phase-selection logic;
- layer boundaries;
- convergence tolerances;
- conditional control flow associated with physical phases and solver failure.

The fitting point is approximately 20% of the total planetary mass in the current implementation.

The solver iterates until the inward and outward solutions agree to the configured fitting tolerance.

GSL is used by the project and should remain part of the reference implementation unless there is a compelling technical reason otherwise.

A major goal of the project is to determine how much of this existing numerical workflow can be differentiated without replacing the original scientific algorithm.

---

# 3. Existing Bayesian inference capability

MAGRATHEA already contains a Bayesian/MCMC inference path, making it unusually suitable as an AD benchmark.

The current repository provides **Mode 8: MCMC Composition Inference**.

The relevant call chain should be investigated beginning with approximately:

```text
src/main.cpp
    |
    +-- mcmcsample(...)
          |
          +-- metropolis_hastings(...)
                  |
                  +-- log_likelihood(...)
                          |
                          +-- fitting_method(...)
                                  |
                                  +-- planetary structure calculation
```

The principal inference code is currently in:

```text
src/compfind.cpp
src/compfind.h
```

The existing likelihood takes observed planet mass and radius with Gaussian uncertainties.

For parameters

\[
\theta =
(M,f_{\rm core},f_{\rm mantle},f_{\rm water}),
\]

the code calculates component masses

\[
M_{\rm core}=f_{\rm core}M,
\]

\[
M_{\rm mantle}=f_{\rm mantle}M,
\]

\[
M_{\rm water}=f_{\rm water}M,
\]

with the remaining mass assigned to the atmosphere when applicable.

The full solver produces

\[
R_{\rm model}=R(M,f_{\rm core},f_{\rm mantle},
f_{\rm water}).
\]

The current code implements essentially

\[
\chi^2_M =
\left(
\frac{M-M_{\rm obs}}{\sigma_M}
\right)^2,
\]

\[
\chi^2_R =
\left(
\frac{R_{\rm model}-R_{\rm obs}}{\sigma_R}
\right)^2,
\]

and

\[
\boxed{
\log{\cal L}
=
-\frac12
\left(
\chi^2_M+\chi^2_R
\right).
}
\]

This existing likelihood should be retained as the initial AD objective.

Do not invent a synthetic loss unless required for an isolated unit test.

---

# 4. Primary AD experiment

Implement a differentiable version of the forward calculation

\[
\boldsymbol{\theta}
\rightarrow R_{\rm planet}
\rightarrow \log{\cal L}
\]

and calculate

\[
\boxed{
\nabla_{\boldsymbol{\theta}}\log{\cal L}.
}
\]

The preferred eventual parameter set is a three-layer interior:

\[
\boldsymbol{\theta}
=
(M,f_{\rm core},f_{\rm mantle}),
\]

with

\[
f_{\rm water}
=
1-f_{\rm core}-f_{\rm mantle}.
\]

Thus the independent parameter dimension is initially three.

An alternative unconstrained parameterisation should also be considered, for example transforming unconstrained parameters to the composition simplex using a softmax/log-ratio parameterisation.

This may be preferable for gradient-based optimisation and HMC because it removes explicit constraints such as

\[
f_i\geq 0,
\qquad
\sum_i f_i=1.
\]

The physical forward calculation itself must remain MAGRATHEA.

---

# 5. Staged implementation

Use two stages.

## Stage A — minimal smooth benchmark

First construct the smallest scientifically meaningful smooth problem.

A good starting point is a two-layer core/mantle planet, using a fixed choice of equations of state and model configuration.

Use something similar to the default Earth-like model.

The independent parameters could be

\[
\theta=(M,f_{\rm core}),
\qquad
f_{\rm mantle}=1-f_{\rm core}.
\]

Calculate

\[
R(M,f_{\rm core})
\]

and

\[
\log{\cal L}(M,f_{\rm core}).
\]

This stage is intended primarily to establish and validate the AD implementation.

Try to arrange the active scientific code path so that the complete example contains approximately **1,000–5,000 lines of relevant C/C++ source**, excluding third-party GSL implementation code.

Do not artificially rewrite the physical algorithm merely to reach a line-count target.

## Stage B — three-layer inference example

Extend the validated implementation to

\[
(M,f_{\rm core},f_{\rm mantle},f_{\rm water})
\]

with

\[
f_{\rm core}
+
f_{\rm mantle}
+
f_{\rm water}
=1
\]

and no atmosphere initially.

This gives a forward model suitable for inference of the water content of a terrestrial/exoplanet interior.

The preferred real science case is **TRAPPIST-1 f**, following Rice et al. (2025).

---

# 6. AD requirements

The purpose is to demonstrate differentiation of a pre-existing **native C++ scientific algorithm**.

There is no known parameter-derivative implementation in the MAGRATHEA source tree. Confirm this independently before implementation by searching the selected repository commit for:

```text
autodiff
automatic differentiation
adjoint
sensitivity
parameter gradient
variational
dR/d
dM/d
```

Distinguish physical derivatives such as

\[
dP/dr
\]

or thermodynamic quantities such as

\[
dT/dP
\]

from parameter sensitivities. The former do **not** constitute an existing derivative implementation.

The main result must expose a native C/C++ derivative interface such as

```cpp
double log_likelihood(...);

GradientResult log_likelihood_gradient(...);
```

or an equivalent interface providing

```text
objective
gradient
```

in a single application.

Do not count the following as satisfying the principal AD objective:

- finite differences;
- symbolic differentiation performed externally;
- rewriting the forward model in JAX;
- rewriting it in Julia/ForwardDiff;
- a Python-level differentiable surrogate;
- differentiating a replacement neural emulator;
- merely wrapping the executable and perturbing its inputs.

If an AD technology based on operator overloading, source transformation, compiler transformation, LLVM/Enzyme, CoDiPack, AD.hpp or another native C/C++ approach is selected, document exactly how derivatives propagate through the original algorithm.

Keep the implementation sufficiently modular that the AD technology can subsequently be replaced or compared with another AD method.

---

# 7. Differentiability audit

Before modifying the code, produce a call graph of the active forward-model path and classify operations into:

```text
smooth arithmetic
root solves
ODE integration
adaptive step-size decisions
phase selection
max/min/clamping
convergence tests
early exits
table interpolation
discrete phase transitions
error/failure paths
```

Pay particular attention to MAGRATHEA's phase logic.

The code dynamically selects equations of state according to pressure and temperature and may backtrack to locate phase boundaries.

These operations can create piecewise differentiable behaviour.

Do **not** attempt initially to prove differentiability at a phase boundary.

Instead define a nominal parameter point sufficiently far from phase switches and other branch changes that the same computational branch remains active under small parameter perturbations.

The primary claim should therefore be:

> AD correctly calculates derivatives of the implemented numerical forward model within a locally smooth branch of the MAGRATHEA calculation.

Later experiments may explicitly investigate what happens when phase boundaries move or change topology.

---

# 8. Implicit solver considerations

A particularly important research question is differentiation through numerical solves.

Identify all iterative solutions on the active path, including:

- EOS inversion;
- shooting parameters;
- matching conditions;
- adaptive ODE integration;
- phase-boundary location.

Determine whether AD should initially differentiate **through the actual iterations** or whether selected converged solves should eventually be differentiated using an **implicit-function derivative**.

For V1, prefer differentiation through the existing implementation if practical because this best demonstrates AD through ordinary scientific C++.

Do not replace the solver by an analytic derivative model unless necessary.

Record:

\[
N_{\rm iterations},
\qquad
N_{\rm ODE\ steps},
\qquad
N_{\rm EOS\ evaluations}
\]

for both nominal and perturbed calculations where practical.

This will help diagnose apparent derivative failures caused by changes in numerical execution path.

---

# 9. Validation

The derivative result must be verified independently.

Use at least the following three validation levels.

## V1 — primal equivalence

For identical parameters, the AD-enabled forward model must reproduce the original MAGRATHEA result.

Verify at least:

\[
R_{\rm AD}
\approx
R_{\rm original}
\]

to a tolerance substantially tighter than the scientific accuracy requirement.

Where possible also compare:

\[
R_{\rm core},
\quad
R_{\rm mantle},
\quad
P(r),
\quad
\rho(r)
\]

for representative models.

The introduction of AD must not materially alter the primal calculation.

## V2 — finite-difference gradient verification

At smooth test points calculate centred finite differences

\[
g_i^{\rm FD}(h)
=
\frac{
J(\theta+h e_i)-J(\theta-h e_i)
}{
2h
},
\]

where

\[
J=-\log{\cal L}
\]

or equivalently use \(\log{\cal L}\) consistently throughout.

Compare against

\[
g_i^{\rm AD}.
\]

Perform an \(h\)-sweep over several orders of magnitude.

A successful test should display the expected regime:

\[
\text{large }h:
\quad
\text{truncation error},
\]

followed by a minimum,

then

\[
\text{small }h:
\quad
\text{floating-point cancellation}.
\]

The AD gradient should lie near the finite-difference convergence plateau/minimum.

Report both

\[
|g_i^{\rm AD}-g_i^{\rm FD}|
\]

and a robust relative error.

Do not perform validation points directly on known phase boundaries or branch discontinuities.

## V3 — directional derivative

For a random normalised direction \(v\), verify

\[
v^\top\nabla J
\]

against

\[
\frac{
J(\theta+h v)-J(\theta-h v)
}{
2h
}.
\]

This is especially useful after increasing the number of active parameters.

Repeat using several random directions.

---

# 10. Scientific Bayesian demonstration

After validating gradients, demonstrate that they have a useful statistical interpretation.

MAGRATHEA already includes random-walk Metropolis–Hastings inference in Mode 8.

Preserve this as a baseline.

Compare at least:

\[
\text{Metropolis-Hastings}
\]

against a gradient-based MAP calculation using

\[
\text{BFGS or L-BFGS}.
\]

The MAP objective can be

\[
-\log p(\theta|D)
=
-\log{\cal L}(\theta)
-\log p(\theta).
\]

If priors are uniform in composition over the permitted simplex, treat constraints carefully rather than differentiating through hard clipping.

If successful, optionally proceed to a gradient-based Bayesian sampler such as HMC/NUTS, but this is **not required for the first AD demonstration**.

The central deliverable is the gradient-enabled C++ forward model, not the sampler.

---

# 11. TRAPPIST-1 f science case

The preferred real-data extension is the inference problem studied by:

**Rice, D. R., Huang, C., Steffen, J. H. & Vazan, A. (2025),  
“Uncertainties in the Inference of Internal Structure: The Case of TRAPPIST-1 f,”  
The Astrophysical Journal, 986(1), 2.  
DOI: 10.3847/1538-4357/add34b.**

This paper explicitly uses MAGRATHEA to investigate the interior of TRAPPIST-1 f from mass and radius measurements.

It studies uncertainty in the inferred water mass fraction and the effects of assumptions concerning:

- core mass fraction;
- mantle-to-core ratio;
- mantle mineralogy;
- core composition;
- hydrosphere model;
- temperature;
- EOS uncertainty;
- observational uncertainties.

The paper reports a water mass fraction of approximately

\[
16.2\%\pm9.9\%
\]

when the core mass fraction is allowed to vary broadly, and approximately

\[
6.9\%\pm2.0\%
\]

for an Earth-like mantle-to-core ratio.

Do not assume these numbers must be reproduced exactly by the current repository without first determining the precise model assumptions, EOS versions, priors and observational inputs used in the publication.

The first task should therefore be to establish a reproducible configuration corresponding as closely as possible to the published TRAPPIST-1 f calculation.

Record any differences between the publication version and the current MAGRATHEA v2 implementation.

---

# 12. Why this is a useful AD benchmark

The example is intended to demonstrate something stronger than differentiation of a closed-form astrophysical equation.

MAGRATHEA provides the computational pattern

\[
\theta
\rightarrow
\mathrm{EOS}
\rightarrow
\mathrm{root\ solves}
\rightarrow
\mathrm{ODE\ integration}
\rightarrow
\mathrm{shooting}
\rightarrow
R_{\rm planet}
\rightarrow
\log{\cal L}.
\]

Consequently it tests AD through a realistic scientific numerical application.

This is analogous to much larger inference problems of the form

\[
\theta
\rightarrow
\text{complex simulation}
\rightarrow
\text{observables}
\rightarrow
\log{\cal L}.
\]

The principal scientific question is:

> Can a conventional C++ astrophysical forward model, written without derivative information, be made differentiable with relatively limited modification, while retaining its original numerical algorithm and producing gradients accurate enough for optimisation and Bayesian inference?

---

# 13. Performance measurements

Measure separately:

\[
T_{\rm primal}
\]

for one ordinary forward evaluation and

\[
T_{\rm grad}
\]

for one objective-plus-gradient evaluation.

Report

\[
\frac{T_{\rm grad}}{T_{\rm primal}}.
\]

Compare this against centred finite differences.

For \(N_p\) parameters, a centred finite-difference gradient requires approximately

\[
2N_p
\]

forward evaluations.

Report actual timings rather than theoretical complexity alone.

Also measure peak memory where possible.

For reverse-mode AD, investigate the amount of derivative state generated by:

- adaptive ODE integration;
- iterative EOS calculations;
- shooting iterations.

For forward mode, investigate scaling as the number of active parameters increases.

---

# 14. Code-size requirement

One reason for selecting MAGRATHEA is to construct a compact, inspectable example.

Identify the **minimal original MAGRATHEA source subset** needed to execute the selected planet model and likelihood.

Target approximately

\[
1000\text{--}5000
\]

lines of relevant C/C++ where reasonably possible.

The line count should exclude:

- GSL source code;
- plotting utilities;
- unused MAGRATHEA modes;
- unrelated EOS definitions;
- tests not required by the example;
- documentation.

Do not distort the implementation merely to satisfy an exact line count.

Report:

```text
Original MAGRATHEA files used
Relevant original LOC
AD-specific new LOC
Test/driver LOC
```

---

# 15. Reproducibility

The completed example should build from a clean checkout on Linux.

Provide a minimal build/run sequence.

Record:

```text
compiler and version
compiler flags
GSL version
MAGRATHEA commit
AD tool/version
CPU architecture
```

Provide one deterministic benchmark configuration wherever randomness is unnecessary.

For stochastic inference, set explicit RNG seeds for reproducibility.

Retain the original MIT copyright/licence notices in derived source files as appropriate.

---

# 16. Required deliverables

Produce the project as a reproducible mini-study containing:

1. **Repository assessment**

   Explain the relevant MAGRATHEA architecture, active files, call graph and approximate LOC.

2. **Scientific definition**

   Define the forward model, parameters, observables and likelihood mathematically.

3. **Differentiability audit**

   Document loops, root solves, phase changes, adaptive integration, discontinuities and solver failure modes.

4. **Minimal forward-model driver**

   A standalone or minimally coupled C++ executable evaluating

   \[
   J(\theta).
   \]

5. **AD implementation**

   The same application providing

   \[
   J(\theta),\qquad \nabla J(\theta).
   \]

6. **Primal regression tests**

   Verify agreement with unmodified MAGRATHEA.

7. **Gradient validation**

   Implement V1–V3 including finite-difference step-size sweeps and directional derivatives.

8. **Performance benchmark**

   Compare primal, AD-gradient and finite-difference gradient costs.

9. **Inference demonstration**

   At minimum perform a gradient-based MAP optimisation.

10. **Comparison with existing Mode 8**

    Compare the MAP and local posterior structure with the existing Metropolis-Hastings inference where practical.

11. **Real science example**

    Preferably reproduce or approximately reproduce a TRAPPIST-1 f configuration based on Rice et al. (2025).

12. **Technical report**

    Document where AD works directly, where modifications were required, numerical pathologies encountered, and implications for differentiating larger astrophysical simulation codes.

---

# 17. Publications and scientific provenance

The following publications should be read and cited.

## Primary MAGRATHEA methods paper

**Huang, C., Rice, D. R. & Steffen, J. H. (2022)**  
*MAGRATHEA: an open-source spherical symmetric planet interior structure code*  
Monthly Notices of the Royal Astronomical Society, **513**, 5256–5269.  
DOI: **10.1093/mnras/stac1133**

This is the fundamental description of the MAGRATHEA algorithm, equations of state, layered planetary model, shooting method, validation and original software design.

## Current MAGRATHEA v2 software publication

**Rice, D. R., Huang, C., Royer, R., Daspute, M., Mittal, K., Journaux, B., Steffen, J. H. & Vazan, A. (2026)**  
*Magrathea v2: A planetary interior modeling platform in C++*  
Journal of Open Source Software, **11(125)**, 10692.  
DOI: **10.21105/joss.10692**

Use this when describing or publishing work based on the current codebase.

## Primary inference/science benchmark

**Rice, D. R., Huang, C., Steffen, J. H. & Vazan, A. (2025)**  
*Uncertainties in the Inference of Internal Structure: The Case of TRAPPIST-1 f*  
The Astrophysical Journal, **986(1)**, 2.  
DOI: **10.3847/1538-4357/add34b**

This is the most directly relevant publication for the AD project because MAGRATHEA is used as an astrophysical forward model in an inverse problem based on measured planetary mass and radius.

## Important precursor / EOS application

**Huang, C., Rice, D. R., Grande, Z. M., Smith, D., Smith, J. S., Boisvert, J. H., Tschauner, O., et al. (2021)**  
*Implications of an improved water equation of state for water-rich planets*  
Monthly Notices of the Royal Astronomical Society, **503**, 2825.  
DOI: **10.1093/mnras/stab645**

This work motivated part of MAGRATHEA's treatment of high-pressure water and illustrates the sensitivity of inferred planetary radii to EOS assumptions.

## Additional published MAGRATHEA applications

Consult the repository's `citations.md` and, where relevant, cite applications including:

- Childs et al. (2023), *Composition constraints of the TRAPPIST-1 planets from their formation*, MNRAS 524, 3749–3768, DOI 10.1093/mnras/stad2110.
- Dou, Carter & Leinhardt (2024), *Formation of super-Mercuries via giant impacts*, MNRAS 529, 2577, DOI 10.1093/mnras/stae644.
- Daspute et al. (2025), *Potential Interior Structures and Habitability of Super-Earth Exoplanets LHS 1140 b, K2-18 b, TOI-1452 b, and TOI-1468 c*, ApJ 979, DOI 10.3847/1538-4357/ad9ba9.
- Steffen et al. (2025), *Effect of Galactic Chemical Evolution on Exoplanet Properties*, ApJ 991, DOI 10.3847/2041-8213/ae0457.
- Lozovsky (2026), *The Uncertainty in Water Mass Fraction of Wet Planets*, ApJ 997, DOI 10.3847/1538-4357/ae2c56.
- Schulze, Hinkel, Panero & Unterborn (2026), *Toward Reliable Interpretations of Small-exoplanet Compositions: Comparisons and Considerations of Equations of State and Materials Used in Common Rocky Planet Models*, PSJ 7, DOI 10.3847/PSJ/ae2ea2.

---

# 18. Initial implementation decision

Before writing substantial AD code, answer the following concrete questions:

```text
1. What is the smallest MAGRATHEA call path that returns planet radius?

2. Which exact source files does that path require?

3. What is the resulting C/C++ LOC?

4. Can the two-layer Earth-like case remain on a fixed smooth phase branch
   over a useful neighbourhood of parameter space?

5. Which parameters can safely be made active first?

6. Does the adaptive RKF implementation differentiate cleanly with the
   selected AD technology?

7. Does GSL introduce an opaque boundary to differentiation?

8. If GSL is opaque, which small pieces must be exposed/replaced while
   keeping the MAGRATHEA algorithm unchanged?

9. Which branches change under small finite-difference perturbations?

10. Can the existing log_likelihood() be differentiated directly?

11. What AD changes are required in EOS.cpp, hydro.cpp, phase.cpp and the
    fitting/shooting routines?

12. Is forward or reverse AD preferable for the initial 2–3 parameter
    problem?

13. At what parameter dimension would reverse mode become preferable?

14. What is the measured AD/primal runtime ratio?

15. Can the AD gradient drive BFGS to the same high-likelihood region found
    by the existing Metropolis-Hastings calculation?
```

Do not proceed by assumption where these questions can be answered by inspecting or experimentally testing the code.

---

# 19. Success criteria

The project is successful if it demonstrates all of the following:

\[
\boxed{\text{real published astrophysical C++ model}}
\]

\[
\boxed{\text{existing Bayesian forward-model use case}}
\]

\[
\boxed{\text{no pre-existing parameter derivative implementation}}
\]

\[
\boxed{\text{native AD through the scientific code}}
\]

\[
\boxed{\text{primal result unchanged}}
\]

\[
\boxed{\text{AD gradient independently validated by finite differences}}
\]

\[
\boxed{\text{gradient useful for optimisation/inference}}
\]

and preferably

\[
\boxed{\text{approximately 1--5 kLOC active scientific example}}.
\]

The final emphasis should not merely be that the derivative is numerically correct. The important result is that a conventional published astrophysical simulation/forward model can acquire accurate derivatives with relatively limited intervention, enabling gradient-based inference techniques that were not available in the original implementation.

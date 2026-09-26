# Tier B: derivation runs by function and variant

| tier | function | variant | n | verified | 1st-attempt APPROVE | false success | attempts (mean/med) | wall s (med, min-max) | agent s (med) | cost $ (mean, min-max) | tokens in/out (mean) | V1 med | V2 med | findings by rule | blinding viol. | errors | off-pin |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| B | burgers_steps | full | 5 | 100% | 100% | 0% | 1/1 | 387 (317-431) | 361 | 1.79 (1.48-2.00) | 1778353/35814 | 1.2e-10 | 1.8e-15 | R4:2 R5:2 R7:1 R8:1 R9:1 format:2 other:1 | 0 | 0 | 0 |
| B | libor_pathwise | full | 5 | 100% | 100% | 0% | 1/1 | 432 (399-547) | 406 | 2.05 (1.74-2.49) | 2.0e+06/44101 | 1.6e-09 | 7.1e-15 | R7:1 format:3 other:8 | 0 | 0 | 0 |
| B | lorenz_rk4 | full | 5 | 80% | 100% | 0% | 1/1 | 249 (220-268) | 223 | 1.26 (1.04-1.53) | 1052312/22717 | 1.6e-09 | 2.7e-15 | R5:1 R7:1 format:2 | 1 | 0 | 0 |
| B | piecewise_mix | full | 5 | 100% | 100% | 0% | 1/1 | 248 (190-261) | 221 | 1.14 (0.99-1.30) | 1.1e+06/20224 | 9.3e-11 | 4.4e-16 | R4:3 format:3 | 0 | 0 | 0 |
| B | roe_flux | full | 5 | 100% | 100% | 0% | 1/1 | 397 (339-413) | 371 | 1.81 (1.54-2.04) | 1.7e+06/37513 | 2.6e-10 | 1.8e-15 | R4:2 R7:1 format:3 other:1 | 0 | 0 | 0 |
| B | stencil_inplace | full | 5 | 100% | 100% | 0% | 1/1 | 310 (275-334) | 285 | 1.50 (1.33-1.72) | 1.3e+06/28773 | 2.7e-11 | 3.3e-16 | R5:1 R6:1 R7:1 format:1 other:1 | 0 | 0 | 0 |

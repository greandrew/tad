# Tier B: derivation runs by function and variant

| tier | function | variant | n | verified | 1st-attempt APPROVE | false success | attempts (mean/med) | wall s (med, min-max) | agent s (med) | cost $ (mean, min-max) | tokens in/out (mean) | V1 med | V2 med | findings by rule | blinding viol. | errors | off-pin |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| B | burgers_steps | full | 5 | 100% | 80% | 0% | 1.20/1 | 416 (377-934) | 375 | 2.16 (1.72-2.80) | 2.0e+06/40597 | 3.2e-11 | 8.9e-16 | R4:1 R5:1 R7:3 format:2 other:9 | 0 | 0 | 0 |
| B | libor_pathwise | full | 5 | 100% | 100% | 0% | 1/1 | 514 (468-550) | 472 | 2.21 (2.05-2.40) | 2.5e+06/45970 | 1.7e-13 | 3.6e-15 | R7:1 format:3 other:9 | 0 | 0 | 0 |
| B | lorenz_rk4 | full | 5 | 100% | 100% | 0% | 1/1 | 254 (233-291) | 213 | 1.22 (1.09-1.36) | 1070241/21606 | 9.8e-10 | 1.1e-15 | R5:1 R7:1 format:1 other:1 | 0 | 0 | 0 |
| B | piecewise_mix | full | 5 | 100% | 100% | 0% | 1/1 | 255 (241-289) | 214 | 1.18 (1.03-1.28) | 1.1e+06/20937 | 9.4e-11 | 4.4e-16 | R4:2 format:2 other:2 | 0 | 0 | 0 |
| B | roe_flux | full | 5 | 100% | 100% | 0% | 1/1 | 427 (369-901) | 386 | 1.98 (1.66-2.39) | 1.9e+06/37311 | 1.4e-09 | 1.8e-15 | R6:1 R7:1 format:2 other:3 | 0 | 0 | 0 |
| B | stencil_inplace | full | 5 | 100% | 80% | 0% | 1.20/1 | 324 (308-745) | 283 | 1.82 (1.40-3.26) | 1.7e+06/35116 | 1.4e-14 | 2.8e-16 | R1:1 R4:2 R5:2 R6:2 R7:2 R9:1 format:3 other:7 | 0 | 0 | 0 |

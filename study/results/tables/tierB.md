# Tier B: derivation runs by function and variant

| tier | function | variant | n | verified | 1st-attempt APPROVE | false success | attempts (mean/med) | wall s (med, min-max) | agent s (med) | cost $ (mean, min-max) | tokens in/out (mean) | V1 med | V2 med | findings by rule | blinding viol. | errors | off-pin |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| B | burgers_steps | full | 5 | 100% | 100% | 0% | 1/1 | 308 (301-412) | 287 | 1.52 (1.34-1.91) | 1.2e+06/33358 | 2.0e-10 | 8.9e-16 | R4:1 R5:2 R7:1 format:2 | 0 | 0 | 0 |
| B | libor_pathwise | full | 5 | 100% | 100% | 0% | 1/1 | 491 (390-556) | 469 | 2.13 (1.66-2.47) | 2134628/46212 | 7.7e-10 | 3.6e-15 | R4:1 R5:2 R7:1 format:4 other:2 | 0 | 0 | 0 |
| B | lorenz_rk4 | full | 5 | 100% | 100% | 0% | 1/1 | 259 (230-373) | 238 | 1.45 (1.21-1.75) | 1257437/27621 | 1.1e-08 | 8.9e-15 | R5:1 R7:1 format:1 | 0 | 0 | 0 |
| B | piecewise_mix | full | 5 | 100% | 100% | 0% | 1/1 | 224 (205-236) | 203 | 1.11 (0.99-1.20) | 947050/20218 | 9.3e-11 | 4.4e-16 | R4:2 format:2 | 0 | 0 | 0 |
| B | roe_flux | full | 5 | 100% | 100% | 0% | 1/1 | 392 (305-414) | 370 | 1.75 (1.47-1.94) | 1.5e+06/37797 | 1.2e-10 | 8.9e-16 | R4:1 format:2 other:3 | 0 | 0 | 0 |
| B | stencil_inplace | full | 5 | 100% | 100% | 0% | 1/1 | 308 (275-414) | 287 | 1.50 (1.16-1.89) | 1.2e+06/31064 | 2.3e-11 | 2.2e-16 | R4:1 R5:2 R6:2 R7:2 format:3 other:3 | 0 | 0 | 0 |

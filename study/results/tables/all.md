# All tiers: derivation runs by function and variant

| tier | function | variant | n | verified | 1st-attempt APPROVE | false success | attempts (mean/med) | wall s (med, min-max) | agent s (med) | cost $ (mean, min-max) | tokens in/out (mean) | V1 med | V2 med | findings by rule | blinding viol. | errors | off-pin |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| A | ba_reproj | full | 5 | 100% | 100% | 0% | 1/1 | 307 (276-342) | 288 | 1.50 (1.32-1.68) | 1.3e+06/29732 | 2.1e-10 | 3.6e-15 | format:1 | 0 | 0 | 0 |
| A | ba_weight | full | 5 | 100% | 100% | 0% | 1/1 | 109 (106-123) | 91 | 0.58 (0.52-0.65) | 495842/8222 | 4.9e-12 | 5.6e-17 | none | 0 | 0 | 0 |
| A | gmm_beta | full | 5 | 100% | 80% | 0% | 1.20/1 | 255 (235-429) | 236 | 1.43 (1.01-2.16) | 1.1e+06/27915 | 1.2e-10 | 8.9e-16 | R5:4 R7:1 format:5 other:9 | 0 | 0 | 0 |
| A | gmm_log_wishart | full | 5 | 100% | 100% | 0% | 1/1 | 237 (225-274) | 219 | 1.20 (1.11-1.32) | 956049/22650 | 2.9e-10 | 3.6e-15 | R5:1 R6:1 format:1 | 0 | 0 | 0 |
| A | gmm_loglik | full | 5 | 100% | 100% | 0% | 1/1 | 263 (249-276) | 244 | 1.27 (1.20-1.34) | 912790/25585 | 3.5e-10 | 1.3e-15 | R3:1 R5:3 R7:8 format:6 other:9 | 0 | 0 | 0 |
| A | llsq_term | full | 5 | 100% | 40% | 0% | 1.80/2 | 428 (250-605) | 408 | 2.01 (1.33-3.23) | 1545947/36846 | 6.1e-11 | 8.9e-16 | R4:3 R5:3 R7:4 format:3 other:13 | 0 | 0 | 0 |
| A | ode_rk4_step | full | 5 | 100% | 100% | 0% | 1/1 | 232 (230-269) | 214 | 1.13 (1.06-1.24) | 869771/22676 | 1.8e-11 | 2.2e-16 | R5:1 R6:1 format:1 other:1 | 0 | 0 | 0 |
| E0 | f_example | full | 2 | 100% | 100% | 0% | 1/1.0 | 117 (114-119) | 95 | 0.57 (0.44-0.70) | 368634/8320 | 8.8e-11 | 1.4e-16 | none | 0 | 0 | 0 |

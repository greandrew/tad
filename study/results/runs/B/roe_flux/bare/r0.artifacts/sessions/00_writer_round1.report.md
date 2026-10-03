I've written `roe_flux_adj` in `src/adjoint/roe_flux_adj.hpp` and its test in `tests/adjoint/test_roe_flux.cpp`. The test builds and passes all three checks: 3 test cases and 6070 assertions, with no failures.

**The adjoint** follows the same pattern as the existing adjoints such as `piecewise_mix_adj` and `hydro_rhs_adj`. Every intermediate value gets its own variable in the forward pass, and the reverse pass goes back through them in the opposite order. The two entropy-fix tests on the sound waves are each decided once, from plain values, and that decision picks the same branch on the way back. The inputs `qL`/`qR` are only read, and the three `F` outputs are each written once.

**The test** splits the six inputs and three outputs into separate arguments, the way `test_hydro_rhs` does. It checks all outputs together, and also checks each output on its own for V2 and V3. In the SI case the energy flux is about 10⁴ times the mass flux, so checking them together would hide errors in the smaller one. There are seven cases:
- subsonic flow, moving right and moving left;
- near-sonic flow with the entropy fix active, on each side;
- supersonic flow;
- a Sod-like strong jump;
- air in SI units.

The only real kink in the function is |ũ| at ũ = 0. The V1 points stay well away from it, and V2/V3 get points that sit exactly on it. The entropy-fix switch at |λ| = δ has no kink: the value and its slope match on both sides. So random points can land on either side without causing trouble.

Two things to know:
- **Permissions:** compound shell commands and running the test binary directly were blocked here, so I ran it through `ctest --test-dir build -R adjoint_roe_flux -V`.
- **Registry:** I didn't add an entry to `adjoints.toml`, since you didn't ask for one and its entries are written at review time.

The largest V2 error, 1.4e-9, comes from the SI-air energy-flux check. The check scales its tolerance by the size of the result, which is around 1e5 or more there, so it passed. Every other case was at most 2.7e-15.

Tests: V1 max rel err 9.3889e-10 | V2 max abs err 1.39698e-09 | V3 ok
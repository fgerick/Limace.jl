# kore reference: anelastic inertial modes in a full-sphere polytrope

This reference is for the hydro-only anelastic step (see `ANELASTIC_PLAN.md`, §5.4).

The setup:
- rotating, viscous full sphere with a polytropic density ρ₀ = θⁿ (Lane–Emden, θ(0) = 1);
- wall at x = r_out (with x = r·r_out);
- no-slip wall, uniform ν, neutral buoyancy;
- rotation time scale, Ek = 1e-4.

## To run
1. Install kore and note the commit hash here.
2. Copy `parameters.py` to kore's `bin/parameters.py`.
3. Run:
   ```
   mpiexec -n 2 ./bin/assemble.py
   mpiexec -n 2 ./bin/solve.py
   ```
4. `eigenvalues0.dat` then holds one row per eigenvalue: `Re(λ) Im(λ)`.

Cases to run:
- (a) m = 1, symm = −1, itau = ±1 (spin-over);
- (b) m = 2, symm = 1, itau = 0.5.

Run each for r_out = 0.5 and 0.9.

Run once more with `structure = 'Boussinesq'` to calibrate the sign of Im(λ) against Limace.

## Results

kore commit: _(to be filled in)_. Run with `mpiexec -n 4 ./bin/solve.py`.

### Case (a): r_out = 0.5, m = 1, symm = −1, itau = 1, Ek = 1e-4, N = 160

| kore λ | Limace λ (`Viscous(80; m=1)`) |
|---|---|
| −0.023825 + 1.003034i | −0.0238253985 + 1.0030338321i |
| −0.069352 + 1.034974i | −0.0693521810 + 1.0349738676i |
| −0.131456 + 1.022136i | −0.1314558162 + 1.0221361337i |
| −0.090172 + 0.854183i | −0.0901722421 + 0.8541825557i |
| −0.143063 + 0.892132i | −0.1430627283 + 0.8921318635i |

The largest relative difference is 6e-7, which is kore's printed precision. Limace with N = 60 and N = 80 agree to 1e-9.

The sign convention of Im(λ) is the same in both codes (spin-over at +1.003i), so the Boussinesq calibration run is not needed.

Limace computes both equatorial symmetries at once, so it also finds the symmetric modes, e.g. −0.0453 + 1.0440i.

Tested in `test/anelastic.jl`.

### Case M2: magnetic, `B0 = 'G21 dipole'`, insulating, no-slip, m = 1, symm = −1

Parameters: `parameters_mhd.py`. Same as case (a), plus `magnetic = 1`, Le = 0.1, Em = 1e-4.

kore's background field is B₀ = ∇×∇×(h(r) P₁(cosθ) r) with h = r/6 − r³/10 (unnormalised Legendre polynomial). In Limace this is the poloidal `BasisElement` with s = h and factor √(4π/3).

| kore λ | Limace λ (`Viscous(70; m=1)`, `Insulating(70; m=1)`) |
|---|---|
| −0.029762 + 1.011435i | −0.0297620989 + 1.0114351049i |
| −0.071393 + 1.077166i | −0.0713926433 + 1.0771657782i |
| −0.093395 + 0.896422i | −0.0933954118 + 0.8964221359i |
| −0.141012 + 0.983247i | −0.1410116936 + 0.9832467151i |
| −0.127012 + 1.102397i | −0.1270120295 + 1.1023969362i |

The largest relative difference is 5e-7. N = 50 and N = 70 agree to 7e-8.

Tested in `test/anelastic.jl` (N = 50).

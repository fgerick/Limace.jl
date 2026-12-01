# kore bin/parameters.py for the Limace anelastic (hydro-only) benchmark.
#
# Damped inertial modes of a rotating, viscous, full-sphere polytrope
# (rho0 = theta^n, Lane-Emden, theta(0) = 1), no-slip wall, neutral buoyancy
# (no entropy equation), rotation time scale, uniform viscosity.
#
# Written against kore `main` (params_default.py layout). Verify variable names
# on the first run and record the kore commit in README.md.

from params_default import default_params

par = default_params()

# ---------------------------------------------------------------- physics switches
par.hydro = 1
par.thermal = 0          # neutral buoyancy: no entropy equation
par.magnetic = 0
par.compositional = 0

# ---------------------------------------------------------------- reference state
par.structure = 'polytrope'   # anelastic: any structure other than 'Boussinesq'
                              # (use 'Boussinesq' once to fix sign conventions)
par.polytrope_n = 1.0         # n = 1: theta = sin(xi)/xi, xi1 = pi (analytic in Limace)
par.r_out = 0.5               # wall at x = r*r_out; must be < 1 (rho -> 0 at x = 1)
                              # second case: 0.9
par.diffusivity = 'uniform'   # nu(r) = 1

# ---------------------------------------------------------------- geometry / mode
par.ricb = 0                  # full sphere
par.bco = 1                   # no-slip outer wall (bci ignored for ricb = 0)

# case (a): spin-over, m = 1, equatorially antisymmetric (toroidal l = 1)
par.m = 1
par.symm = -1
# case (b): uncomment
# par.m = 2
# par.symm = 1

# ---------------------------------------------------------------- scales
par.timescale = 'rotation'    # Gaspard = 1, ViscosD = Ek
par.Ek = 1e-4                 # must be set before set_scales()
par.set_scales()
par.Beyonce = 0

# ---------------------------------------------------------------- resolution
par.ncpus = 2
par.N = 160                   # even; full sphere uses N/2 polynomials per parity
par.lmax = par.ellmax(par.ncpus, par.g, par.m, par.N)   # lmax - m + 1 divisible by 2*ncpus

# ---------------------------------------------------------------- solver
par.which_eigenpairs = 'TM'   # closest to target (shift-and-invert)
par.nev = 5
par.rtau = 0.0                # Re(lambda): growth rate, negative = damped
par.itau = 1.0                # Im(lambda): case (a) spin-over |omega| ~ 1; case (b): 0.5
                              # kore: negative Im(lambda) is prograde; try +-1

# kore bin/parameters.py for the Limace anelastic MHD benchmark (ANELASTIC_PLAN.md §10.5).
#
# Case M1: hydro case (a) (polytrope n = 1, r_out = 0.5, m = 1, symm = -1, no-slip,
# Ek = 1e-4) plus a Malkus background field B0 = s phi_hat (toroidal, B0_r = 0 at
# the wall) and an insulating wall.
# M0 (calibration): set structure = 'Boussinesq'.
# M2: B0 = 'G21 dipole', B0_tor = None.
# M3: as M2 with bco = 0 (stress-free).
# Parameter names are taken from params_default.py on kore main. Check them on the first run.

from params_default import default_params

par = default_params()

# ---------------------------------------------------------------- physics switches
par.hydro = 1
par.thermal = 0
par.magnetic = 1
par.compositional = 0

# ---------------------------------------------------------------- reference state
par.structure = 'polytrope'   # M0: 'Boussinesq'
par.polytrope_n = 1.0
par.r_out = 0.78
par.diffusivity = 'uniform'

# ---------------------------------------------------------------- background field
par.B0 = 'G21 dipole' # no poloidal part (M2: 'G21 dipole')
#par.B0_tor = 'Malkus'         # B0 = s phi_hat (M2: None)
par.B0_tor = None         # B0 = s phi_hat (M2: None)
par.cnorm_tor = 1             # keep 1; the amplitude is set by Le
par.mantle = 'insulator'

# ---------------------------------------------------------------- geometry / mode
par.ricb = 0
par.bco = 1                   # no-slip (M3: 0, stress-free)
par.m = 1
par.symm = -1

# ---------------------------------------------------------------- scales
par.timescale = 'rotation'
par.Ek = 1e-4
par.Le = 1e-2                 # Lorentz factor Hendrik = Le**2
par.Em = 1e-4                 # magnetic Ekman number, Pm = Ek/Em = 1
par.set_scales()
par.Beyonce = 0

# ---------------------------------------------------------------- resolution
par.ncpus = 2
par.N = 160
par.lmax = par.ellmax(par.ncpus, par.g, par.m, par.N)

# ---------------------------------------------------------------- solver
par.which_eigenpairs = 'TM'
par.nev = 5
par.rtau = 0.0
par.itau = 1.0                # spin-over branch, shifted by the field

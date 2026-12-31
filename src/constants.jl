const GAUSSIAN_TIME_CUTOFF_SIGMA = 3.5*sqrt(log(256))

# conversion factors to atomic units, x[au] = x[unit] * au_unit, from the CODATA 2022 values (https://physics.nist.gov/constants).
# the same values are used in the Fortran and Python versions of the library
const au_as   = 1/24.188843265864    # attosecond in a.u.
const au_m    = 1/5.29177210544e-11  # m in a.u.
const au_cm   = 1/5.29177210544e-9   # cm in a.u.
const au_nm   = 1/5.29177210544e-2   # nm in a.u.
const au_c    = 137.035999177        # c (speed of light) in a.u. == 1/alpha
const au_eV   = 1/27.211386245981    # eV in a.u.
const au_J    = 1/4.3597447222060e-18 # J in a.u.
const au_m_He = 7294.29954171        # m of He nucleus in a.u.
const au_m_n  = 1838.68366200        # m of neutron in a.u.
# derived: W/cm^2 = J/(s cm^2), and I = c E0^2 / 8π in a.u.
const au_wcm2 = au_J / (1e18*au_as * au_cm^2) # W/cm^2 in a.u.
const au_wcm2toel2 = 8π/au_c * au_wcm2        # W/cm^2 in a.u. for (peak) electric field squared

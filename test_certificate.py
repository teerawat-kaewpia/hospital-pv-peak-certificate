"""Unit tests of the exact critical PV scale kappa() of step 19 (no data needed): python test_certificate.py

kappa() is read from 19_certificate_adequacy_consensus.py without running the step. It is checked against
  - hand-computed cases, including the edge cases: no PV in any zone, no-PV load exactly at the cap and within the
    tolerance above it, load already below the cap, ties between breakpoints, zero load in a producing zone;
  - rejection of non-finite or negative inputs;
  - a brute-force reference on 20,000 random intervals (1-5 zones, some without PV): the net import
    G(k) = sum_z max(0, L_z - k E_z) is evaluated directly, kappa is finite iff the no-PV load is within the cap,
    G(kappa) <= C + 1e-6, and G(kappa - 1e-6) > C whenever kappa > 1e-6 (kappa is the smallest such scale)."""
import numpy as np
src = open('19_certificate_adequacy_consensus.py', encoding='utf-8').read()
ns = {'np': np}; exec(src[src.index('CERT_TOL = '):src.index('def exact_kstar')], ns)
kappa, TOL = ns['kappa'], ns['CERT_TOL']
G = lambda L, E, k: float(np.clip(np.asarray(L, float) - k*np.asarray(E, float), 0, None).sum())

def check(name, cond):
    if not cond: raise AssertionError(name)
    print('ok ', name)

# hand-computed cases (kW)
check('below cap -> 0', kappa([100, 50], [10, 5], 200) == 0.0)
check('one zone, linear', abs(kappa([100], [10], 40) - 6.0) < 1e-12)
check('two zones, second segment', abs(kappa([100, 30], [10, 10], 20) - 8.0) < 1e-12)        # breakpoints 3, 10; G(8) = 20
check('two zones, first segment', abs(kappa([100, 30], [10, 10], 70) - 3.0) < 1e-12)         # G(3) = 70 + 0
check('tied breakpoints', abs(kappa([50, 50], [10, 10], 40) - 3.0) < 1e-12)
check('zero load in producing zone', abs(kappa([0, 100], [10, 10], 40) - 6.0) < 1e-12)
check('no-PV load above cap -> inf', kappa([100, 50], [0, 5], 90) == np.inf)
check('no-PV load at cap -> largest breakpoint', abs(kappa([90, 50], [0, 5], 90) - 10.0) < 1e-12)
check('no-PV load within tolerance above cap -> largest breakpoint', abs(kappa([90 + 0.5*TOL, 50], [0, 5], 90) - 10.0) < 1e-12)
check('no-PV load beyond tolerance -> inf', kappa([90 + 2*TOL, 50], [0, 5], 90) == np.inf)
check('no PV at all, load within tolerance -> 0 (former IndexError)', kappa([60, 30 + 0.5*TOL], [0, 0], 90) == 0.0)
check('no PV at all, load above cap -> inf', kappa([60, 40], [0, 0], 90) == np.inf)
check('negative PV treated as no output', kappa([100, 50], [-1, 5], 90) == np.inf)
for bad, args in (('NaN load', ([np.nan, 1], [1, 1], 1)), ('NaN PV', ([1, 1], [np.nan, 1], 1)), ('inf cap', ([1], [1], np.inf)), ('negative load', ([-1, 5], [1, 1], 1))):
    try: kappa(*args); raise AssertionError(bad + ' accepted')
    except ValueError: print('ok ', bad, 'rejected')

# brute-force reference
rng = np.random.default_rng(20261209); n_inf = n_fin = 0
for _ in range(20000):
    nz = rng.integers(1, 6); L = rng.uniform(0, 500, nz); E = rng.uniform(0, 100, nz)
    E[rng.random(nz) < 0.3] = 0.0
    if rng.random() < 0.05: E[:] = 0.0
    C = rng.uniform(0, 1.2*L.sum())
    if rng.random() < 0.05: C = float(L[E <= 0].sum()) + rng.choice([0.0, 0.5*TOL, 2*TOL])  # boundary cases
    k = kappa(L, E, C); F0 = float(L[E <= 0].sum())
    if F0 > C + TOL:
        assert k == np.inf, (L, E, C, k); n_inf += 1; continue
    assert np.isfinite(k) and k >= 0, (L, E, C, k)
    assert G(L, E, k) <= C + TOL + 1e-9*max(1.0, C), (L, E, C, k, G(L, E, k))
    if k > 1e-6 and F0 <= C: assert G(L, E, k - 1e-6) > C - 1e-9, (L, E, C, k)
    n_fin += 1
print(f'ok  brute force: {n_fin} finite and {n_inf} infinite cases agree')
print('all tests passed')

"""Step 19i: benchmark of the exact certificate (Proposition 1, Corollary 1) against linear programming at +2 degC.

For each of the 42 months and each orientation set of step 19d (present orientation only, roof arrays, roof + west), the
month-by-month LP of step 19d (smallest total capacity that holds the cap with the zone-level balance, HiGHS) is compared with
  - the certificate: a month is PV-infeasible for every mix of the set iff, in some on-peak interval, the summed load of the
    zones in which no orientation of the set produces exceeds the cap by more than CERT_TOL = 1e-6 kW (Corollary 1, same
    tolerance as step 19), and
  - for the present orientation, the exact critical scale of Proposition 1 (tab_exact_kcrit.csv, step 19).
LP outcomes are kept apart: status 0 (optimal), 2 (proven infeasible) and any other status (solver failure, which stops the
script in month_lp of step 19d). For every optimal LP, the solution is checked against the zone balance and the cap
(largest constraint violation, kW). A month counts as LP-infeasible only with status 2.
Run times (10 repetitions) are printed but not stored, so that the result file is reproducible. They compare different tasks:
the LP returns the smallest capacity, the certificate only decides whether a finite capacity exists.
Inputs: as step 19d, plus results_a31.json and tab_exact_kcrit.csv. Output: results_a35.json."""
import time, json, numpy as np, pandas as pd
src = open('19d_orientation_reallocation.py', encoding='utf-8').read().split('# ---------------- (ii) smallest capacity per month')[0]
exec(src)
CERT_TOL = 1e-6
EXK = pd.read_csv('tab_exact_kcrit.csv'); EXK = EXK[(EXK.dT == 2.0) & (EXK.theta == 0.0)].set_index('month').k_exact

def certificate(os_):
    E = np.stack([PROF['ratio'][o] for o in os_], axis=2).sum(axis=2)
    return [m for m in MONTHS if (Lz[np.where(on & (mon == m))[0]]*(E[np.where(on & (mon == m))[0]] <= 1e-12)).sum(axis=1).max() > CAP[m] + CERT_TOL]

def violation(m, os_, x):
    """Largest violation (kW) of the zone balance max(0, L - sum_o x_o E_o) summed over zones <= cap, for an optimal mix x."""
    idx = np.where(on & (mon == m))[0]
    G = sum(np.clip(Lz[idx, z] - sum(x[j]*PROF['ratio'][o][idx, z]*2 for j, o in enumerate(os_)), 0, None) for z in range(3))
    return float(max(0.0, (G - CAP[m]).max()))

RES = {}
for sname, os_ in SETS_C.items():
    sol = {m: month_lp(m, os_, 'ratio') for m in MONTHS}                  # raises on any status other than 0 or 2
    st = pd.Series({m: s for m, (s, _) in sol.items()})
    k_lp = pd.Series({m: (float(x.sum()) if s == 0 else np.inf) for m, (s, x) in sol.items()})
    cert = certificate(os_)
    r = dict(months=len(MONTHS), lp_status_counts={'optimal (0)': int((st == 0).sum()), 'infeasible (2)': int((st == 2).sum()), 'other': int((~st.isin([0, 2])).sum())},
             lp_infeasible=sorted(st.index[st == 2]), certificate_infeasible=sorted(cert),
             lp_max_constraint_violation_kW=float(max(violation(m, os_, x) for m, (s, x) in sol.items() if s == 0)))
    r['classification_agrees'] = r['lp_infeasible'] == r['certificate_infeasible']
    if sname.startswith('A'):
        a, b = EXK.reindex(MONTHS).values, k_lp.reindex(MONTHS).values; fin = np.isfinite(a) & np.isfinite(b)
        r['exact_vs_lp_finite_months'] = int(fin.sum()); r['exact_vs_lp_max_abs_diff'] = float(np.abs(a[fin] - b[fin]).max())
        r['finiteness_agrees'] = bool((np.isfinite(a) == np.isfinite(b)).all())
    RES[sname] = r
    # run time over 10 repetitions (LP: building and solving the 42 programmes; certificate: masking and maxima for 42 months)
    TL, TC = [], []
    for _ in range(10):
        t0 = time.perf_counter(); [month_lp(m, os_, 'ratio') for m in MONTHS]; TL.append(time.perf_counter() - t0)
        t0 = time.perf_counter(); certificate(os_); TC.append(time.perf_counter() - t0)
    print(sname, {k: v for k, v in r.items() if 'infeasible' not in k},
          f'LP median {np.median(TL):.2f} s ({min(TL):.2f}-{max(TL):.2f}), certificate median {np.median(TC):.3f} s ({min(TC):.3f}-{max(TC):.3f})', flush=True)
json.dump(RES, open('results_a35.json', 'w'), indent=1)
print('done')

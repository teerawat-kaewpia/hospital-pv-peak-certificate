"""Step 19d: does re-orienting PV change the need for flexibility? (+2 degC, reference model, zone-level balance,
monthly cap on the 30-min on-peak proxy.)

Case A: expansion of the present fleet with its measured profile (steps 18-19).
Case B: PV of other orientations added to (B-add) or replacing (B-realloc) the present fleet, with the zone shares of
        the present fleet. Orientation profiles are derived zone by zone from the measured output and the measured GHI:
            E_o,zt = E_zt * POA_o,t / POA_ref,t,
        with POA from the Erbs decomposition and Hay-Davies transposition at the interval midpoint and 'ref' the effective
        orientation of the present fleet, fitted to its measured output (clear-sky ratio below 20 W/m2 of POA_ref). This
        'ratio' case keeps the measured clouds, dropouts and outages in every orientation. In the 'outage-filled' case,
        daylight intervals in which a zone of the present fleet delivered (almost) nothing are treated as outages that new
        arrays would not share: every orientation, including the present one, is modelled there from the measured GHI
        (c x POA, c fitted), or, where the GHI sensor also failed, from the clear-sky irradiance times the median clearness
        index of the same calendar month and half hour.
        Orientation sets: roof (tilt <= 15 deg: present, east 10, south 10, west 10) and roof + west (adding west 30 deg
        and a west facade at 90 deg). Capacities x_o are multiples of the present 2,513.28 kWp. Roof area is not known and
        enters only as a capacity budget.
  (i)  Orientation-independent certificate: month m is PV-infeasible for a set O iff some on-peak interval has
       sum_z L_zt 1[E_o,zt <= theta P_z dt for every o in O] > C_m (theta = 0, 1, 5 %, present-climate output).
  (ii) Smallest total capacity that holds each monthly cap (LP, B-add with x_present >= 1).
  (iii) Fixed total capacity K = 1, 2, 4 (B-realloc, sum x_o = K): one orientation mix for all 42 months that minimises
       the largest excess over the caps (LP), i.e. the smallest flexibility power any mix of the set can leave.
Case C: battery (threshold dispatch) for the K = 2 optimal mixes ('ratio' case): recorded events, design dropout
        (d = 0.90, D = 3 h) and robust sizing over U_B (design-day placement, 32 members), compared with case A.
Outputs: results_a31.json, tab_orientation_monthly.csv, tab_orientation_fixedK.csv."""
import json, numpy as np, pandas as pd, pvlib
from scipy.optimize import linprog
from scipy.sparse import coo_matrix, vstack, hstack, identity, csr_matrix
src = open('15_extreme_dropout_stress.py', encoding='utf-8').read().split('ROWS = []; BASE = {}')[0]
exec(src)     # S, WL, WE, used, on, mon, day, hr, capv, CAP, load_dT, pv, design_days, IDX, STARTS, simulate, size, DT_H, ed, E0
RATED = 2513.28; ZKWP = np.array([2256.24, 207.06, 49.98]); LAT, LON = 19.91, 99.83
OUT = {}

# ---------------- solar geometry and plane-of-array irradiance ----------------
t = (S.index - pd.Timedelta(minutes=15)).tz_localize('Asia/Bangkok')
loc = pvlib.location.Location(LAT, LON, 'Asia/Bangkok', 390)
sp = loc.get_solarposition(t); cs = loc.get_clearsky(t, model='ineichen')
ghi = np.clip(S.G.fillna(0).values, 0, None); dni_x = pvlib.irradiance.get_extra_radiation(t).values
ELEV = 90 - sp.zenith.values
erbs = pvlib.irradiance.erbs(ghi, sp.zenith.values, t)
def poa(tilt, az, g=ghi, dni=erbs['dni'], dhi=erbs['dhi']):
    r = pvlib.irradiance.get_total_irradiance(tilt, az, sp.apparent_zenith.values, sp.azimuth.values, np.asarray(dni), g, np.asarray(dhi),
                                              dni_extra=dni_x, model='haydavies')
    return np.nan_to_num(np.asarray(r['poa_global']), nan=0.0)
def poa_cs(tilt, az): return poa(tilt, az, cs.ghi.values, cs.dni.values, cs.dhi.values)
E0n = np.nan_to_num(E0)
day_ok = (ghi > 50) & (E0n > 0)
best = None
for tilt in (0, 5, 10, 15, 20, 25):
    for az in range(90, 271, 15):
        p = poa(tilt, az)[day_ok]; c = (E0n[day_ok]*p).sum()/(p*p).sum(); r2 = 1 - ((E0n[day_ok] - c*p)**2).sum()/((E0n[day_ok] - E0n[day_ok].mean())**2).sum()
        if best is None or r2 > best[0]: best = (r2, tilt, az, c)
        if tilt == 0: break
R2, TILT0, AZ0, C0 = best
OUT['present_fit'] = dict(tilt=TILT0, azimuth=AZ0, R2=R2, kWh_per_Wm2=C0)
ORI = {'present': (TILT0, AZ0), 'east 10': (10, 90), 'south 10': (10, 180), 'west 10': (10, 270), 'west 30': (30, 270), 'west facade 90': (90, 270)}
SETS = {'roof': ['present', 'east 10', 'south 10', 'west 10'], 'roof + west': list(ORI)}
P0, P0cs = poa(*ORI['present']), poa_cs(*ORI['present'])
EZ0 = E0n[:, None]*WE                                           # measured zone output (kWh)
ZOUT = (EZ0 <= 0.005*ZKWP[None, :]*DT_H) & (ELEV[:, None] > 5) & (cs.ghi.values[:, None] > 100)   # zone outages in daylight
kt = pd.Series(np.where((ghi > 0) & (cs.ghi.values > 100), ghi/np.maximum(cs.ghi.values, 1), np.nan), index=S.index)
ktm = kt.groupby([kt.index.month, kt.index.hour*2 + kt.index.minute//30]).median()
KT = np.nan_to_num(ktm.reindex(list(zip(S.index.month, S.index.hour*2 + S.index.minute//30))).values, nan=0.5)
OUT['present_fit'].update(zone_outage_intervals=[int(ZOUT[:, z].sum()) for z in range(3)], zone_outage_on_peak=[int((ZOUT[:, z] & on).sum()) for z in range(3)],
                          ghi_missing_in_outages=int((ZOUT.any(axis=1) & (ghi < 50)).sum()))
print('effective present orientation and outages', OUT['present_fit'], flush=True)
def profile(o, method):
    """Per-unit (x = 1 means 2,513.28 kWp in the present zone shares) zone PV series (n x 3, kWh), present climate."""
    if o == 'present': base = EZ0.copy()
    else:
        Po, Pocs = poa(*ORI[o]), poa_cs(*ORI[o])
        r = np.where(P0 >= 20, Po/np.maximum(P0, 1e-9), np.where(P0cs > 1, Pocs/np.maximum(P0cs, 1e-9), 0.0))
        base = EZ0*np.clip(r, 0, 10)[:, None]
    if method == 'outage-filled':
        g = np.where(ghi >= 50, poa(*ORI[o]), KT*poa_cs(*ORI[o]))          # measured GHI, or clear sky x median clearness
        fill = C0*g[:, None]*(ZKWP/RATED)[None, :]
        base = np.where(ZOUT, fill, base)
    return base
dT = 2.0; L = load_dT(dT)
FT = np.where(E0n > 0, pv(dT)/np.where(E0n > 0, E0n, 1.0), 1.0)    # PV temperature factor at +2 degC (same for all orientations)
METHODS = ('ratio', 'outage-filled')
RAW = {m: {o: profile(o, m) for o in ORI} for m in METHODS}       # present climate: low-PV threshold, as in step 18
PROF = {m: {o: RAW[m][o]*FT[:, None] for o in ORI} for m in METHODS}
late = (hr >= 15.5) & on
OUT['orientation_energy'] = {o: dict(annual_rel=float(PROF['ratio'][o].sum()/PROF['ratio']['present'].sum()),
                                     after_1530_rel=float(PROF['ratio'][o][late].sum()/PROF['ratio']['present'][late].sum())) for o in ORI}
print('energy relative to present (all / after 15:30 on-peak):', {o: (round(v['annual_rel'], 2), round(v['after_1530_rel'], 2)) for o, v in OUT['orientation_energy'].items()}, flush=True)
Lz = L[:, None]*WL*2                                          # kW
MONTHS = list(CAP.index)
def req_z(Ez):
    """Shaving power (kW) for zone PV Ez (n x 3, kWh) under the zone-level balance."""
    G = (L[:, None]*WL - np.minimum(L[:, None]*WL, Ez)).sum(axis=1)
    return np.where(on, np.clip(G*2 - capv, 0, None), 0.0)

# ---------------- (i) orientation-independent certificate ----------------
SETS_C = {'A (present only)': ['present'], **SETS}
def floor_set(method, os_, th):
    absent = np.ones(Lz.shape, bool)
    for o in os_: absent &= RAW[method][o] <= th*ZKWP[None, :]*DT_H + 1e-12
    return (Lz*absent).sum(axis=1)
CERT = []
for method in METHODS:
    for sname, os_ in SETS_C.items():
        for th in (0.0, 0.01, 0.05):
            Dinf = pd.Series(floor_set(method, os_, th)[on]).groupby(mon[on]).max()
            inf_m = [m for m in MONTHS if Dinf[m] > CAP[m] + 1e-6]
            CERT.append(dict(method=method, set=sname, theta=th, infeasible=len(inf_m), months=inf_m))
G0 = floor_set('ratio', ['present'], 0.0); BIND = []
for m in next(c['months'] for c in CERT if c['set'] == 'A (present only)' and c['theta'] == 0 and c['method'] == 'ratio'):
    idx = np.where(on & (mon == m))[0]; i = idx[np.argmax(G0[idx])]
    BIND.append(dict(month=m, time=str(S.index[i]), ghi=float(ghi[i]), sun_elevation=float(ELEV[i]), after_sunset=bool(ELEV[i] <= 0),
                     zones_without_PV=[z + 1 for z in range(3) if EZ0[i, z] <= 1e-12], zone_outage=[z + 1 for z in range(3) if ZOUT[i, z]],
                     excess_kW=float(G0[i] - CAP[m])))
OUT['certificate'] = CERT; OUT['binding_intervals'] = BIND
print(pd.DataFrame(CERT).drop(columns='months').to_string(), '\n', pd.DataFrame(BIND).to_string(), flush=True)

# ---------------- LP helpers ----------------
def lp_blocks(idx, os_, method):
    n = len(idx); no = len(os_)
    A1 = []; rhs = []
    for z in range(3):
        Ez = np.stack([PROF[method][o][idx, z] for o in os_], axis=1)*2           # kW per unit x
        A1.append(hstack([csr_matrix(-Ez), coo_matrix((-np.ones(n), (np.arange(n), z*n + np.arange(n))), shape=(n, 3*n))]))
        rhs.append(-Lz[idx, z])
    return A1, rhs
def month_lp(m, os_, method):
    idx = np.where(on & (mon == m))[0]; n = len(idx); no = len(os_)
    A1, rhs = lp_blocks(idx, os_, method)
    A2 = hstack([csr_matrix((n, no)), hstack([identity(n)]*3)])
    A = vstack(A1 + [A2]).tocsr(); b = np.concatenate(rhs + [np.full(n, CAP[m])])
    c = np.concatenate([np.ones(no), np.zeros(3*n)])
    bounds = [(1.0 if o == 'present' else 0, None) for o in os_] + [(0, None)]*(3*n)
    res = linprog(c, A_ub=A, b_ub=b, bounds=bounds, method='highs')
    # status 0 = optimal, 2 = proven infeasible; anything else (iteration limit, unbounded, numerical difficulties) is a
    # solver failure and must not be counted as PV-infeasibility
    if res.status not in (0, 2): raise RuntimeError(f'LP for month {m} ({os_}): status {res.status}, {res.message}')
    return res.status, (res.x[:no] if res.status == 0 else None)
def joint_lp(os_, method, K):
    idx = np.where(on)[0]; n = len(idx); no = len(os_)
    A1, rhs = lp_blocks(idx, os_, method)
    A1 = [hstack([a, csr_matrix((n, 1))]) for a in A1]
    A2 = hstack([csr_matrix((n, no)), hstack([identity(n)]*3), csr_matrix(-np.ones((n, 1)))])
    A = vstack(A1 + [A2]).tocsr(); b = np.concatenate(rhs + [capv[idx]])
    Aeq = csr_matrix(np.concatenate([np.ones(no), np.zeros(3*n + 1)])[None, :])
    c = np.zeros(no + 3*n + 1); c[-1] = 1.0
    res = linprog(c, A_ub=A, b_ub=b, A_eq=Aeq, b_eq=[K], bounds=[(0, None)]*(no + 3*n + 1), method='highs')
    assert res.status == 0, res.message
    return float(res.x[-1]), dict(zip(os_, map(float, res.x[:no])))

# ---------------- (ii) smallest capacity per month (B-add) ----------------
EXT = pd.read_csv('tab_exact_kcrit.csv'); EXT = EXT[(EXT.dT == 2.0) & (EXT.theta == 0.0)].set_index('month')
MR = []
for method in METHODS:
    for m in MONTHS:
        row = dict(method=method, month=m, k_A_exact_step19=float(EXT.k_exact[m]))
        for sname, os_ in SETS_C.items():
            st, x = month_lp(m, os_, method)
            row[f'k_{sname}'] = float(x.sum()) if st == 0 else np.inf
            row[f'mix_{sname}'] = {o: round(float(v), 3) for o, v in zip(os_, x)} if st == 0 else None
        MR.append(row)
    print('(ii) LPs done', method, flush=True)
MRT = pd.DataFrame(MR); MRT.to_csv('tab_orientation_monthly.csv', index=False)
cls = lambda k: 'PV-feasible' if k <= 6 + 1e-9 else ('PV-limited' if np.isfinite(k) else 'PV-infeasible')
KC = ['k_A (present only)', 'k_roof', 'k_roof + west']
SUMM = {}
for method, g in MRT.groupby('method'):
    fa = np.isfinite(g['k_A (present only)'])
    SUMM[method] = dict(classes={c: g[c].map(cls).value_counts().to_dict() for c in KC},
                        median_k_feasible={c: float(g[c][g[c] <= 6].median()) for c in KC},
                        months_k_reduced_roof_west=int(((g['k_roof + west'] < g['k_A (present only)'] - 1e-6) & fa).sum()),
                        median_k_reduction_pct=float(((1 - g['k_roof + west']/g['k_A (present only)'])*100)[fa & (g['k_A (present only)'] > 1 + 1e-9)].median()),
                        lp_vs_exact_max_abs=float((g['k_A (present only)'] - g.k_A_exact_step19)[np.isfinite(g.k_A_exact_step19)].abs().max()) if method == 'ratio' else None)
OUT['monthly'] = dict(summary=SUMM, rows=MR)
print('(ii)', json.dumps(SUMM, indent=1, default=float), flush=True)

# ---------------- (iii) fixed total capacity, one mix for all months ----------------
FK = []
for K in (1.0, 2.0, 4.0):
    for method in METHODS:
        FK.append(dict(K=K, case='A (present orientation)', method=method, P_kW=float(req_z(K*PROF[method]['present']).max()), mix={'present': K}))
        for sname, os_ in SETS.items():
            s, mix = joint_lp(os_, method, K)
            FK.append(dict(K=K, case=f'B ({sname})', method=method, P_kW=max(s, 0.0), mix={o: round(v, 3) for o, v in mix.items()}, mix_full=mix))
    print('(iii) K =', K, [(r['case'], r['method'], round(r['P_kW'])) for r in FK if r['K'] == K], flush=True)
FKT = pd.DataFrame(FK); FKT.to_csv('tab_orientation_fixedK.csv', index=False)
OUT['fixed_K'] = FK

# ---------------- Case C: battery for the K = 2 mixes ----------------
def series(mix, method='ratio'): return sum(v*PROF[method][o] for o, v in mix.items())
def stressed_z(Ez, depth, dur, groups):
    """Design dropout on zone PV (n x 3), worst start per day as in step 15."""
    E = Ez.copy()
    for g in groups:
        for d in g:
            ii = IDX[d]; bestv, bs = -1.0, None
            for s in STARTS:
                win = (hr[ii] >= s) & (hr[ii] < s + dur); e = E[ii].copy(); e[win] *= (1 - depth)
                Lzi = L[ii][:, None]*WL[ii]; G = (Lzi - np.minimum(Lzi, e)).sum(axis=1)
                ex = np.clip(G*2 - capv[ii], 0, None)*on[ii]; score = ex.max() + 1e-3*ex.sum()
                if score > bestv: bestv, bs = score, win
            E[ii[bs]] *= (1 - depth)
    return E
UBM = [(d, D, n) for d in (0.5, 0.75, 0.9, 1.0) for D in (1.0, 2.0, 3.0, 4.0) for n in (1, 3)]
DD = {n: design_days(L, n) for n in (1, 3)}
BAT = []
for case in ('A (present orientation)', 'B (roof)', 'B (roof + west)'):
    r = next(x for x in FK if x['K'] == 2.0 and x['case'] == case and x['method'] == 'ratio')
    Ez = series(r.get('mix_full', r['mix']))                       # full-precision LP mix (the rounded mix is for display only)
    Ph, Eh = size(req_z(Ez))
    d390 = size(req_z(stressed_z(Ez, 0.9, 3.0, DD[1])))
    sz = [size(req_z(stressed_z(Ez, d, D, DD[n]))) for d, D, n in UBM]
    Pr, Er = max(p for p, e in sz), max(e for p, e in sz)
    BAT.append(dict(case=case, mix=r['mix'], P_LP_kW=r['P_kW'], P_hist_kW=Ph, E_hist_kWh=Eh, P_d09_3h_kW=d390[0], E_d09_3h_kWh=d390[1], P_UB_kW=Pr, E_UB_kWh=Er,
                    annual_PV_rel=float(Ez.sum()/(2*PROF['ratio']['present'].sum()))))
    print('(C)', {a: (round(b) if isinstance(b, float) else b) for a, b in BAT[-1].items()}, flush=True)
OUT['battery_K2'] = BAT
json.dump(OUT, open('results_a31.json', 'w'), indent=1, default=float)
print('done')

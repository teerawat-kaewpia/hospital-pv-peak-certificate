"""Step 19g: sensitivity of the main results to the peak bias of the load model, to the counter-misallocation correction
and to zero-export curtailment (+2 degC, k = 2, zone-level balance, monthly cap on the 30-min proxy).

(a) Peak bias. The forward holdout underestimated monthly peaks (step 19c). Upper-tail errors of the holdout model are
    reported for the on-peak intervals above the 95th and 99th percentiles of the observed load. The warming increment of
    the reference model, f(x + dT) - f(x), is then scaled by s = 0.8, 1.072 (= 1/(1 - 0.067), offsetting the mean monthly
    peak bias) and 1.2, and the certificate (theta = 0), the battery for the recorded events and robust sizing over U_B
    (32 members, design-day placement) are recomputed.
(b) Counter-misallocation correction. The flagged import pairs are replaced by their means (as in step 13); the monthly
    caps are taken from the corrected series, and the same results are recomputed.
(c) Zero-export curtailment. Daylight intervals in which a zone's import was within 1% of its load (export control
    possibly limiting the inverters) are counted, with their share of PV energy, their overlap with on-peak intervals and
    with the intervals that set the monthly caps, the battery or the certificate, and the ratio of measured PV output to
    the output expected from the measured GHI in these intervals compared with the other daylight intervals.
Outputs: results_a34.json, tab_bias_correction.csv."""
import json, numpy as np, pandas as pd
src = open('15_extreme_dropout_stress.py', encoding='utf-8').read().split('ROWS = []; BASE = {}')[0]
exec(src)     # S, M, FAM, TN0, TFE, L0, E0, WL, WE, used, on, mon, day, hr, capv, CAP, REF, F0, load_dT, pv, design_days, stressed_pv, simulate, size, DT_H
OUT = {}; dT, k = 2.0, 2.0
UBM = [(d, D, n) for d in (0.5, 0.75, 0.9, 1.0) for D in (1.0, 2.0, 3.0, 4.0) for n in (1, 3)]
def caps_of(L, E):
    G = L - used(L, E, WL, WE); c = pd.Series(G[on]*2).groupby(mon[on]).max(); return c, c.reindex(mon).values
def results(L, Ek, cap_series, cap_vec):
    global capv
    capv = cap_vec                                              # functions of step 15 read the global cap vector
    Lz = L[:, None]*WL*2; absent = (np.nan_to_num(E0)[:, None]*WE) <= 1e-12
    fl = pd.Series((Lz*absent).sum(axis=1)[on]).groupby(mon[on]).max()
    inf_m = [m for m in cap_series.index if fl[m] > cap_series[m] + 1e-6]
    req = lambda E: np.where(on, np.clip((L - used(L, E, WL, WE))*2 - capv, 0, None), 0.0)
    Ph, Eh = size(req(k*Ek))
    sz = [size(req(stressed_pv(L, Ek, k, d, D, design_days(L, n)))) for d, D, n in UBM]
    return dict(infeasible=len(inf_m), months=inf_m, P_hist_kW=Ph, E_hist_kWh=Eh, P_UB_kW=max(p for p, e in sz), E_UB_kWh=max(e for p, e in sz))
Ek = pv(dT); CAP0, CAPV0 = CAP, capv.copy()
ROWS = []
base = results(load_dT(dT), Ek, CAP0, CAPV0); ROWS.append(dict(case='reference', **base)); print('reference', base, flush=True)

# ---------------- (a) peak bias ----------------
cut = pd.Timestamp('2025-01-01'); mf = FAM['GBM, monotone (reference)'](TN0).fit(M[M.index < cut])
T = S[(S.index >= cut) & S.index.isin(M.index)].copy(); T = T[T.on.astype(bool)]
err = (mf.predict(T) - T.L.values)/T.L.values*100; TAIL = {}
for q in (0.95, 0.99):
    sel = T.L.values >= np.quantile(T.L.values, q)
    TAIL[f'P{int(q*100)}'] = dict(n=int(sel.sum()), mean_bias_pct=float(err[sel].mean()), mae_pct=float(np.abs(err[sel]).mean()))
TAIL['all_on_peak'] = dict(n=int(len(err)), mean_bias_pct=float(err.mean()), mae_pct=float(np.abs(err).mean()))
OUT['upper_tail_holdout'] = TAIL; print('upper tail', TAIL, flush=True)
X = S.copy(); X[TFE] = X[TFE] + dT; INC = REF.predict(X) - F0
for s in (0.8, 1.0/(1 - 0.067), 1.2):
    Ls = np.clip(L0 + s*INC, 0, None); r = results(Ls, Ek, CAP0, CAPV0)
    ROWS.append(dict(case=f'increment x {s:.3f}', **r)); print('scale', round(s, 3), r, flush=True)

# ---------------- (b) counter-misallocation correction ----------------
def pair_mean(x):
    x = x.copy(); p1, n1, p2, n2 = x.shift(1), x.shift(-1), x.shift(2), x.shift(-2)
    a = (x > 1.2*np.fmax(p2, n1)) & (p1 < 0.8*p2); b = (x > 1.2*np.fmax(p1, n2)) & (n1 < 0.8*n2)
    v = x.values.copy(); idx = np.arange(len(x))
    for i in idx[a.values]: m_ = (v[i - 1] + v[i])/2; v[i - 1] = v[i] = m_
    for i in idx[b.values & ~a.values]:
        if i + 1 < len(v): m_ = (v[i] + v[i + 1])/2; v[i] = v[i + 1] = m_
    return pd.Series(v, index=x.index)
H = pd.read_pickle('hosp.pkl'); H = H[~H.index.duplicated()]
Bc = pair_mean(H.B); Lc_full = (H.E + Bc - H.X); Lc = Lc_full.reindex(S.index).values
Lc = np.where(np.isfinite(Lc), Lc, L0)
CAPc, CAPVc = caps_of(Lc, np.nan_to_num(E0))
Lc2 = np.clip(Lc + INC, 0, None); r = results(Lc2, Ek, CAPc, CAPVc)
ROWS.append(dict(case='counter-misallocation corrected', **r)); print('corrected', r, flush=True)
RT = pd.DataFrame(ROWS); RT.to_csv('tab_bias_correction.csv', index=False); OUT['cases'] = ROWS
capv = CAPV0

# ---------------- (c) zero-export curtailment ----------------
iv = pd.read_pickle('iv.pkl')
wide = lambda col: iv.pivot_table(index=iv.index, columns='z', values=col).reindex(S.index)
Ez, Bz, Xz = wide('E').values, wide('B').values, np.nan_to_num(wide('X').values)
Lz_meas = Ez + Bz - Xz
import pvlib
t = (S.index - pd.Timedelta(minutes=15)).tz_localize('Asia/Bangkok'); sp = pvlib.location.Location(19.91, 99.83, 'Asia/Bangkok', 390).get_solarposition(t)
daylight = (90 - sp.zenith.values > 10)[:, None] & (Ez > 0)
lim = daylight & (Bz <= 0.01*np.maximum(Lz_meas, 1e-9))
ghi = np.clip(S.G.fillna(0).values, 0, None)
ratio = np.where(ghi[:, None] > 100, Ez/np.maximum(ghi[:, None], 1), np.nan)
bind = set()
for m in CAP0.index:                                       # intervals that set the present monthly caps
    idx = np.where(on & (mon == m))[0]; G = (L0 - used(L0, E0, WL, WE))[idx]; bind.add(int(idx[np.nanargmax(G)]))
B31 = json.load(open('results_a31.json', encoding='utf-8'))['binding_intervals']
cert_idx = {int(S.index.get_loc(pd.Timestamp(b['time']))) for b in B31}
Z = {}
for z in range(3):
    l = lim[:, z]
    Z[f'zone {z + 1}'] = dict(daylight_intervals=int(daylight[:, z].sum()), limited_intervals=int(l.sum()),
                              share_of_daylight_pct=float(l.sum()/max(daylight[:, z].sum(), 1)*100),
                              share_of_zone_PV_energy_pct=float(np.nansum(Ez[l, z])/np.nansum(Ez[:, z])*100),
                              on_peak_limited=int((l & on).sum()),
                              cap_setting_intervals_limited=int(sum(l[i] for i in bind)),
                              certificate_binding_intervals_limited=int(sum(l[i] for i in cert_idx)),
                              ratio_measured_to_GHI_limited=float(np.nanmedian(ratio[l, z])) if l.any() else None,
                              ratio_measured_to_GHI_other=float(np.nanmedian(ratio[daylight[:, z] & ~l, z])))
OUT['curtailment'] = Z
print(RT.drop(columns='months').round(0).to_string(), '\n', json.dumps(Z, indent=1, default=float), flush=True)
json.dump(OUT, open('results_a34.json', 'w'), indent=1, default=float)
print('done')

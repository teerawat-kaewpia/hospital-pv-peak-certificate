"""Step 19b: transfer test of the procedure at a second building (Chiang Rai Rajabhat University, 2025).

Inputs (not published, available on request with the other data):
  data/university_15min_2025.csv  revenue-meter net import of account 020005835092, 15-min kWh, interval-end time stamps
  data/university_pv_daily.csv    daily PV energy of the 10 campus PV systems (501.84 kWp), 2019-2023
  hosp.pkl                        hospital series from step 01a/01b (30-min PV output used as the 2025 PV shape)

The university PV (501.84 kWp) is behind the revenue meter, so the meter records net import B. Interval PV for 2025 was not
recorded; it is estimated from the hospital's measured 30-min PV output in 2025 (same city, same time stamps), per kWp,
scaled by the university capacity and by the median ratio of daily specific yields of the two fleets over their common
days in 2023 (a site-specific performance factor). Gross load L = B + E_hat. No temperature-response model is fitted
(one year of load, no on-site weather), so the warming stress test is replaced by a model-free uniform growth g of the
gross load. Analysis on 30-min intervals as at the hospital; the billed 15-min resolution is a sensitivity case.
Outputs: results_uni.json, tab_uni_scaling.csv, tab_uni_monthly.csv."""
import json, os, numpy as np, pandas as pd, holidays
KWP_U, KWP_H = 501.84, 2513.28
B15 = pd.read_csv('data/university_15min_2025.csv', parse_dates=['end']).set_index('end').kWh
PVD = pd.read_csv('data/university_pv_daily.csv', parse_dates=['date']).set_index('date')
H = pd.read_pickle('hosp.pkl')
# ---------------- PV estimate ----------------
he = H.E.resample('D').sum(min_count=40) / KWP_H
uy = PVD.sum(axis=1, min_count=8) / KWP_U
jj = pd.concat([he.rename('h'), uy.rename('u')], axis=1).dropna(); jj = jj[(jj.h > 0) & (jj.u > 0)]
FACTOR = float((jj.u / jj.h).median()); R_DAILY = float(jj.corr().iloc[0, 1])
Eh = H.E[(H.index > '2025-01-01') & (H.index <= '2026-01-01')]
Eh = Eh.interpolate(limit=4, limit_area='inside')                       # gaps of up to 2 h filled linearly
E30 = Eh / KWP_H * KWP_U * FACTOR                                        # university PV, kWh per 30 min
B30 = B15.resample('30min', label='right', closed='right').sum(min_count=2)
D = pd.concat([B30.rename('B'), E30.rename('E')], axis=1).dropna(); D['E'] = D.E.clip(lower=0)
D['L'] = D.B + D.E
start = D.index - pd.Timedelta(minutes=30); th = holidays.TH(years=[2025])
D['hol'] = (start.dayofweek >= 5) | pd.Series(start.date, index=D.index).map(lambda x: x in th)
h = D.index.hour + D.index.minute / 60.0
D['on'] = (~D.hol) & (h > 9) & (h <= 22)                                  # interval end in (09:00, 22:00] on working days
D['m'] = start.to_period('M').astype(str)
on = D.on.values; mon = D.m.values; L = D.L.values; E = D.E.values
def peaks(load, pv, k): return pd.Series(np.clip(load - k*pv, 0, None)[on]*2).groupby(mon[on]).max()       # kW
CAP = peaks(L, E, 1.0)                                                    # present monthly on-peak 30-min peak (cap)
# ---------------- (1) measured response to PV scaling (no load model) ----------------
KS = np.round(np.arange(0, 4.0001, 0.05), 2); rows = []
for k in KS:
    b = np.clip(L - k*E, 0, None); rows.append(dict(k=k, import_GWh=b.sum()/1e6, mean_peak_kW=peaks(L, E, k).mean(), curtail_pct=100*np.clip(k*E - L, 0, None).sum()/max(k*E.sum(), 1e-9)))
SC = pd.DataFrame(rows); i0 = SC.iloc[0]
SC['imp_red_pct'] = 100*(1 - SC.import_GWh/i0.import_GWh); SC['peak_red_pct'] = 100*(1 - SC.mean_peak_kW/i0.mean_peak_kW)
def marg(col, k): a = SC.set_index('k')[col]; return float((a[round(k, 2)] - a[round(k - 0.1, 2)]) / 0.1 / (a[1.0] - a[0.0]) * 100)
SC.to_csv('tab_uni_scaling.csv', index=False)
# ---------------- timing of the monthly peaks (k = 1, measured) ----------------
def peak_rows(load, pv, k):
    s = pd.DataFrame({'v': np.clip(load - k*pv, 0, None)*2, 'E': pv*2, 'm': mon, 'h': h})[on]
    idx = s.groupby('m').v.idxmax(); return s.loc[idx]
G = peak_rows(L, E, 0.0); N = peak_rows(L, E, 1.0)
later = int((N.h.values > G.h.values).sum()); earlier = int((N.h.values < G.h.values).sum())
PVSH_net = float(np.median(N.E.values / (KWP_U*FACTOR) * 100)); PVSH_gross = float(np.median(G.E.values / (KWP_U*FACTOR) * 100))
# ---------------- (2) exact monthly certificate under uniform load growth g ----------------
def kstar(load, pv, cap):
    out = {}
    for m in cap.index:
        sel = on & (mon == m); C = cap[m]/2; kmax = 1.0                    # kWh per 30 min
        for l, e in zip(load[sel], pv[sel]):
            if l <= C: continue
            kv = np.inf if e <= 0 else (l - C)/e
            kmax = max(kmax, kv)
            if kmax == np.inf: break
        out[m] = kmax
    return pd.Series(out)
def floor_m(load, pv): return pd.Series((load*(pv <= 0))[on]*2).groupby(mon[on]).max()
MON = []
for g in (0.0, 0.05, 0.10, 0.20):
    Lg = L*(1 + g); ks = kstar(Lg, E, CAP); fl = floor_m(Lg, E)
    for m in CAP.index:
        st = 'PV-feasible' if ks[m] <= 6 else ('PV-limited' if ks[m] < np.inf else 'PV-infeasible')
        MON.append(dict(g=g, month=m, cap_kW=float(CAP[m]), floor_kW=float(fl[m]), k_crit=float(ks[m]), status=st))
MT = pd.DataFrame(MON); MT.to_csv('tab_uni_monthly.csv', index=False)
SUMM = MT.groupby('g').status.value_counts().unstack(fill_value=0).reset_index().to_dict('records')
KMED = {str(g): float(MT[(MT.g == g) & (MT.status == 'PV-feasible')].k_crit.median()) for g in (0.05, 0.10, 0.20)}
# ---------------- (3) minimum flexibility and storage for the monthly cap (g = 0.10) ----------------
ETA = 0.90; SQ = np.sqrt(ETA)
def requirement(load, pv, k):
    return np.where(on, np.clip(np.clip(load - k*pv, 0, None)*2 - CAP.reindex(mon).values, 0, None), 0.0)   # kW
def simulate(req, P, Eb):
    s = Eb; short = np.zeros(len(req))
    for i, r in enumerate(req):
        if on[i] or r > 0:
            d = min(r, P); need = d*0.5/SQ
            if need > s: d = s*SQ/0.5; need = s
            s -= need; short[i] = r - d
        else: s = min(Eb, s + P*0.5*SQ)
    return short
def size(req):
    P = float(req.max())
    if P <= 1e-9: return 0.0, 0.0
    lo, hi = 0.0, 50000.0
    for _ in range(40):
        mid = (lo + hi)/2; ok = simulate(req, P, mid).max() <= 1e-6; lo, hi = (lo, mid) if ok else (mid, hi)
    return P, hi
FLEX = []
for g in (0.0, 0.10, 0.20):
    for k in (1.0, 1.5, 2.0, 3.0, 4.0, 6.0):
        req = requirement(L*(1 + g), E, k); P, Eb = size(req)
        FLEX.append(dict(g=g, k=k, P_kW=P, E_kWh=Eb, days=int(pd.Series(req > 0).groupby(D.index.date).any().sum()), months=int(pd.Series(req > 0).groupby(mon).any().sum())))
# complete 3-h PV loss on the highest-load working day of each month, worst start 11:00-18:00 (g = 0.10, any k)
Lg = L*(1 + 0.10); dayL = pd.Series(np.where(on, Lg, 0)).groupby(pd.Series(D.index.date)).sum()
dd = pd.Series(pd.to_datetime(dayL.index)); P_full = 0.0; P_full_m = {}
for m in CAP.index:
    days = [d for d in dayL.index if str(pd.Timestamp(d).to_period('M')) == m and dayL[d] > 0]
    if not days: continue
    dbest = max(days, key=lambda d: dayL[d]); sel = (pd.Series(D.index.date) == dbest).values & on
    exc = (Lg[sel]*2 - CAP[m]).max(); P_full_m[m] = max(0.0, float(exc)); P_full = max(P_full, P_full_m[m])
# ---------------- (4) billed 15-min resolution (sensitivity) ----------------
E15 = (E30.reindex(B15.index, method='bfill')/2).fillna(0)                # each 30-min PV value split equally over its two quarters
L15 = B15 + E15; s15 = L15.index - pd.Timedelta(minutes=15); h15 = L15.index.hour + L15.index.minute/60
on15 = ((s15.dayofweek < 5) & ~pd.Series(s15.date, index=L15.index).map(lambda x: x in th)).values & (h15 > 9) & (h15 <= 22)
m15 = s15.to_period('M').astype(str).values
def pk15(k): return pd.Series(np.clip(L15.values - k*E15.values, 0, None)[on15]*4).groupby(m15[on15]).max()
P15 = {k: float(pk15(k).mean()) for k in (0.0, 1.0, 2.0, 4.0)}
# ---------------- (5) sensitivity to the PV performance factor (0.6 and 0.9 instead of the fitted value) ----------------
SENS = []
for fac in (0.6, FACTOR, 0.9):
    Ef = E*fac/FACTOR; Lf = D.B.values + Ef                                # gross load rebuilt with the alternative PV level
    capf = pd.Series(np.clip(Lf - Ef, 0, None)[on]*2).groupby(mon[on]).max()
    a = {k: pd.Series(np.clip(Lf - k*Ef, 0, None)[on]*2).groupby(mon[on]).max().mean() for k in (0.0, 0.9, 1.0, 1.9, 2.0, 2.9, 3.0)}
    mp = {str(k): float((a[round(k - 0.1, 1)] - a[k]) / 0.1 / (a[0.0] - a[1.0]) * 100) for k in (1.0, 2.0, 3.0)}
    st = pd.Series({m: (lambda kv: 'PV-feasible' if kv <= 6 else ('PV-limited' if kv < np.inf else 'PV-infeasible'))(kstar(Lf*1.1, Ef, capf)[m]) for m in capf.index}).value_counts().to_dict()
    SENS.append(dict(factor=float(fac), marginal_peak_pct=mp, status_g10=st))
print('PV-factor sensitivity:', json.dumps(SENS, default=float))
RES = dict(pv_factor=FACTOR, pv_factor_sensitivity=SENS, pv_daily_r=R_DAILY, pv_overlap_days=int(len(jj)), intervals=int(len(D)),
           gross_GWh=float(L.sum()/1e6), pv_GWh=float(E.sum()/1e6), ss_pct=float(100*np.minimum(E, L).sum()/L.sum()),
           mean_peak_gross_kW=float(SC.mean_peak_kW.iloc[0]), mean_peak_net_kW=float(SC.set_index('k').mean_peak_kW[1.0]),
           peak_red_pct_k1=float(SC.set_index('k').peak_red_pct[1.0]), imp_red_pct_k1=float(SC.set_index('k').imp_red_pct[1.0]),
           marginal_peak_pct={str(k): marg('mean_peak_kW', k) for k in (1.0, 2.0, 3.0)}, marginal_import_pct={str(k): marg('import_GWh', k) for k in (1.0, 2.0, 3.0)},
           peak_later=later, peak_earlier=earlier, peak_same=int(len(N) - later - earlier),
           pv_share_at_net_peak_median_pct=PVSH_net, pv_share_at_gross_peak_median_pct=PVSH_gross,
           net_peak_hour_median=float(np.median(N.h)), gross_peak_hour_median=float(np.median(G.h)),
           monthly_status=SUMM, kcrit_median_feasible=KMED, flexibility=FLEX, P_complete_loss_g10_kW=P_full,
           mean_peak_15min_kW=P15, mean_peak_30min_kW={str(k): float(peaks(L, E, k).mean()) for k in (0.0, 1.0, 2.0, 4.0)})
json.dump(RES, open('results_uni.json', 'w'), indent=1, default=float)
print(json.dumps({k: v for k, v in RES.items() if k != 'flexibility'}, indent=1, default=float))
print(pd.DataFrame(FLEX).round(1).to_string(index=False))
print(MT.pivot(index='month', columns='g', values='k_crit').round(2).to_string())

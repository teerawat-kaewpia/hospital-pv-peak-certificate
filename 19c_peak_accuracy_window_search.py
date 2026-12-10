"""Step 19c: peak-specific checks requested in pre-submission review (reference model unless stated, zone-level
balance, monthly cap on the 30-min on-peak proxy).

(A) Peak accuracy of the forward holdout. The reference model is trained on data before 1 January 2025 and predicts
    the gross load from 1 January 2025 to the end of the record (as in step 04). For every test month: observed and
    predicted on-peak monthly maximum (kW), bias, absolute error, timing error of the peak interval (h) and whether the
    predicted peak falls on the same day. The full-data model on the same months is shown for comparison.
(B) Exhaustive dropout-placement search at +2 degC, k = 2 and 4, for the 16 single-day members of U_B (d = 0.50-1.00,
    D = 1-4 h). Every working day of every month and every start between 06:00 and 18:00 (half-hourly) is evaluated.
    For each placement: the largest excess over the cap (kW, sets the battery power) and the shaving energy of the day
    (kWh, sets the battery energy). The MW-setting and MWh-setting placements are identified separately per month and
    overall. Robust sizes over all placements are verified by dispatch simulation (each month's MW-worst and MWh-worst
    placement), and the robust U_B battery of step 18 is tested against every placement. A charging-limited variant
    (0.25 P_B) is applied to three consecutive working days with the largest summed shaving energy.
(C) Load-model sensitivity of the battery: historical sizing, robust U_B sizing with the design-day rule of steps 15/18
    and the exhaustive-placement envelope for the six load-model families at +2 degC, k = 2.
(D) Proxy versus billed 15-min demand in the months that set the battery size (peaks_monthly_checks.csv, step 12).
Outputs: results_a30.json, tab_holdout_peaks.csv, tab_window_search.csv, tab_family_battery.csv."""
import json, numpy as np, pandas as pd
src = open('15_extreme_dropout_stress.py', encoding='utf-8').read().split('ROWS = []; BASE = {}')[0]
exec(src)     # S, M, FAM, TN0, TFE, WL, WE, used, on, mon, day, hr, capv, CAP, REF, F0, L0, E0, load_dT, pv, design_days, IDX, stressed_pv, simulate, size, DT_H, ed
OUT = {}

# ---------------- (A) forward holdout: monthly peak accuracy ----------------
cut = pd.Timestamp('2025-01-01')
mf = FAM['GBM, monotone (reference)'](TN0).fit(M[M.index < cut])
T = S[(S.index >= cut) & S.index.isin(M.index)].copy()
T['pred'] = mf.predict(T); T['full'] = REF.predict(T)
T = T[T.on.astype(bool)]; T['m'] = T.month.astype(str)
HP = []
for m, g in T.groupby('m'):
    io, ip, ifu = g.L.idxmax(), g.pred.idxmax(), g.full.idxmax()
    obs, pre, ful = g.L.max()*2, g.pred.max()*2, g.full.max()*2
    HP.append(dict(month=m, n=len(g), obs_kW=obs, pred_kW=pre, bias_kW=pre - obs, bias_pct=(pre/obs - 1)*100,
                   pred_at_obs_peak_kW=g.pred[io]*2, timing_err_h=(ip - io).total_seconds()/3600, same_day=bool(ip.normalize() == io.normalize()),
                   full_kW=ful, full_bias_pct=(ful/obs - 1)*100, full_timing_err_h=(ifu - io).total_seconds()/3600))
HPT = pd.DataFrame(HP); HPT.to_csv('tab_holdout_peaks.csv', index=False)
te = np.abs(HPT.timing_err_h)
OUT['holdout_peaks'] = dict(months=int(len(HPT)), mean_bias_kW=float(HPT.bias_kW.mean()), mean_bias_pct=float(HPT.bias_pct.mean()),
                            MAE_kW=float(HPT.bias_kW.abs().mean()), MAPE_pct=float(HPT.bias_pct.abs().mean()),
                            max_abs_pct=float(HPT.bias_pct.abs().max()), months_over=int((HPT.bias_kW > 0).sum()),
                            median_abs_timing_h=float(te.median()), same_day=int(HPT.same_day.sum()),
                            within_1h_same_day=int((HPT.same_day & (te <= 1.0)).sum()),
                            mean_level_bias_pct=float(((T.pred - T.L).sum()/T.L.sum())*100),
                            full_model_mean_bias_pct=float(HPT.full_bias_pct.mean()), full_model_MAPE_pct=float(HPT.full_bias_pct.abs().mean()))
print('(A)', json.dumps(OUT['holdout_peaks'], indent=1), '\n', HPT.round(1).to_string(), flush=True)

# ---------------- (B) exhaustive placement search ----------------
WD = [d for d in np.unique(day[on])]
DMON = {d: mon[IDX[d][0]] for d in WD}
STARTS_ALL = np.arange(6.0, 18.01, 0.5)
MEMBERS = [(d, D) for d in (0.5, 0.75, 0.9, 1.0) for D in (1.0, 2.0, 3.0, 4.0)]

def scan(L, Ek, k, depth, dur):
    """Largest excess (kW) and shaving energy (kWh) for every working day x start."""
    rows = []
    for d in WD:
        ii = IDX[d]; h = hr[ii]; E = k*Ek[ii]
        win = (h[None, :] >= STARTS_ALL[:, None]) & (h[None, :] < STARTS_ALL[:, None] + dur)
        e = E[None, :]*(1 - depth*win)
        u = np.minimum(L[ii][None, :, None]*WL[ii][None], e[:, :, None]*WE[ii][None]).sum(axis=2)
        ex = np.clip((L[ii][None, :] - u)*2 - capv[ii][None, :], 0, None)*on[ii][None, :]
        P = ex.max(axis=1); En = ex.sum(axis=1)*DT_H
        for j, s in enumerate(STARTS_ALL): rows.append((d, DMON[d], s, P[j], En[j]))
    return pd.DataFrame(rows, columns=['day', 'month', 'start', 'P_kW', 'E_kWh'])

def place(L, Ek, k, depth, dur, picks):
    """PV series with the dropout applied at the given (day, start) placements."""
    E = k*Ek.copy()
    for d, s in picks:
        ii = IDX[d]; w = (hr[ii] >= s) & (hr[ii] < s + dur); E[ii[w]] *= (1 - depth)
    return E

def sreq(L, E): return np.where(on, np.clip((L - used(L, E, WL, WE))*2 - capv, 0, None), 0.0)

def months_fail(req, P, E):
    u = simulate(req, P, E); return int((pd.Series(u).groupby(mon).max() > 1e-6).sum()), float(u.max())

RB = json.load(open('results_a28.json', encoding='utf-8'))['robust']
PUB = {r['k']: (r['P_B_kW'], r['E_B_kWh']) for r in RB if r['design'].startswith('Robust over U_B')}
WS = []; WSUM = {}
dT = 2.0; L = load_dT(dT); Ek = pv(dT)
for k in (2.0, 4.0):
    rec = requirement(L, k*Ek); Prec = float(rec.max()); Erec = float(pd.Series(rec*DT_H).groupby(day).sum().max())
    Pp, Ep = PUB[k]; per = {}
    for depth, dur in MEMBERS:
        sc = scan(L, Ek, k, depth, dur)
        # design-day placement of steps 15/18 for comparison
        rq_dd = sreq(L, stressed_pv(L, Ek, k, depth, dur, design_days(L, 1)))
        Pdd = float(rq_dd.max()); Edd = float(pd.Series(rq_dd*DT_H).groupby(day).sum().max())
        iP = sc.P_kW.idxmax(); iE = sc.E_kWh.idxmax()
        mP = sc.loc[sc.groupby('month').P_kW.idxmax()]; mE = sc.loc[sc.groupby('month').E_kWh.idxmax()]
        diff_day = int((mP.set_index('month').day != mE.set_index('month').day).sum())
        Pex = max(Prec, float(sc.P_kW.max())); Eex = max(Erec, float(sc.E_kWh.max()))/ed
        fail_place = sc[(sc.P_kW > Pp + 1e-6) | (sc.E_kWh/ed > Ep + 1e-6)]
        row = dict(k=k, depth=depth, dur_h=dur, P_designday_kW=Pdd, E_designday_kWh=Edd/ed, P_exhaustive_kW=Pex, E_exhaustive_kWh=Eex,
                   P_gain_pct=(Pex/Pdd - 1)*100 if Pdd > 0 else 0.0, E_gain_pct=(Eex/(Edd/ed) - 1)*100 if Edd > 0 else 0.0,
                   MW_setting_day=str(pd.Timestamp(sc.day[iP]).date()), MW_setting_start=float(sc.start[iP]),
                   MWh_setting_day=str(pd.Timestamp(sc.day[iE]).date()), MWh_setting_start=float(sc.start[iE]),
                   MW_MWh_same_placement=bool(iP == iE), months_MW_MWh_different_day=diff_day,
                   placements=int(len(sc)), placements_failing_UB_battery=int(len(fail_place)), months_failing_UB_battery=int(fail_place.month.nunique()))
        per[(depth, dur)] = (sc, mP, mE); WS.append(row)
        print(k, depth, dur, {a: (round(b, 1) if isinstance(b, float) else b) for a, b in row.items() if a not in ('k', 'depth', 'dur_h')}, flush=True)
    W = pd.DataFrame([r for r in WS if r['k'] == k])
    Prob, Erob = float(W.P_exhaustive_kW.max()), float(W.E_exhaustive_kWh.max())
    # verification by dispatch simulation: each member with every month's MW-worst and MWh-worst placement
    ver = []; ver_pub = []
    for (depth, dur), (sc, mP, mE) in per.items():
        for picks in (list(zip(mP.day, mP.start)), list(zip(mE.day, mE.start))):
            rq = sreq(L, place(L, Ek, k, depth, dur, picks)); ver.append(months_fail(rq, Prob, Erob)[0]); ver_pub.append(months_fail(rq, Pp, Ep))
    # charging-limited variant: three consecutive working days with the largest summed shaving energy, each at its MWh-worst start
    CL = {}
    for depth, dur in ((0.9, 3.0), (1.0, 4.0)):
        sc = per[(depth, dur)][0]; best = sc.loc[sc.groupby('day').E_kWh.idxmax()].sort_values('day')
        picks = []
        for m, g in best.groupby('month'):
            g = g.reset_index(drop=True); s3 = g.E_kWh.rolling(3).sum(); i = int(s3.idxmax()) if s3.notna().any() else int(g.E_kWh.idxmax())
            picks += list(zip(g.day.iloc[max(0, i - 2):i + 1], g.start.iloc[max(0, i - 2):i + 1]))
        rq = sreq(L, place(L, Ek, k, depth, dur, picks)); rq_dd = sreq(L, stressed_pv(L, Ek, k, depth, dur, design_days(L, 3)))
        CL[f'd{depth:g}_D{dur:g}'] = dict(exhaustive_3day_rate1=size(rq), exhaustive_3day_rate025=size(rq, rate=0.25),
                                          designday_3day_rate1=size(rq_dd), designday_3day_rate025=size(rq_dd, rate=0.25))
        print('charging-limited', k, depth, dur, CL[f'd{depth:g}_D{dur:g}'], flush=True)
    WSUM[str(k)] = dict(P_recorded_kW=Prec, E_recorded_kWh=Erec/ed, P_robust_exhaustive_kW=Prob, E_robust_exhaustive_kWh=Erob,
                        P_robust_step18_kW=Pp, E_robust_step18_kWh=Ep,
                        P_change_pct=(Prob/Pp - 1)*100, E_change_pct=(Erob/Ep - 1)*100,
                        P_setting_member=W.loc[W.P_exhaustive_kW.idxmax(), ['depth', 'dur_h', 'MW_setting_day', 'MW_setting_start']].to_dict(),
                        E_setting_member=W.loc[W.E_exhaustive_kWh.idxmax(), ['depth', 'dur_h', 'MWh_setting_day', 'MWh_setting_start']].to_dict(),
                        verification_months_failing_max=int(max(ver)), step18_battery_months_failing_max=int(max(v[0] for v in ver_pub)),
                        step18_battery_max_exceed_kW=float(max(v[1] for v in ver_pub)),
                        placements_total=int(W.placements.sum()), placements_failing_step18=int(W.placements_failing_UB_battery.sum()),
                        charging_limited=CL)
    print('(B) summary k =', k, json.dumps(WSUM[str(k)], indent=1, default=float), flush=True)
WST = pd.DataFrame(WS); WST.to_csv('tab_window_search.csv', index=False)
OUT['window_search'] = dict(summary=WSUM, members=WS, starts='06:00-18:00 half-hourly, every working day')

# ---------------- (C) load-model sensitivity of the battery (+2 degC, k = 2) ----------------
def load_model(mdl, dT):
    X = S.copy(); X[TFE] = X[TFE] + dT
    return np.clip(L0 + mdl.predict(X) - mdl.predict(S), 0, None)
FB = []; k = 2.0
for name, f in FAM.items():
    mdl = REF if 'reference' in name else f(TN0).fit(M)
    Lf = load_dT(2.0) if 'reference' in name else load_model(mdl, 2.0)
    Ph, Eh = size(requirement(Lf, k*Ek))
    sz = [size(sreq(Lf, stressed_pv(Lf, Ek, k, d, D, design_days(Lf, n)))) for d, D in MEMBERS for n in (1, 3)]
    Pr, Er = max(p for p, e in sz), max(e for p, e in sz)
    Pex = Eex = 0.0
    for depth, dur in MEMBERS:
        sc = scan(Lf, Ek, k, depth, dur); Pex = max(Pex, float(sc.P_kW.max())); Eex = max(Eex, float(sc.E_kWh.max())/ed)
    rec = requirement(Lf, k*Ek); Pex = max(Pex, float(rec.max())); Eex = max(Eex, float(pd.Series(rec*DT_H).groupby(day).sum().max())/ed)
    gross = float(pd.Series(Lf[on]*2).groupby(mon[on]).max().mean())
    FB.append(dict(model=name, gross_peak_kW=gross, P_hist_kW=Ph, E_hist_kWh=Eh, P_UB_kW=Pr, E_UB_kWh=Er, P_UB_exhaustive_kW=Pex, E_UB_exhaustive_kWh=Eex))
    print('(C)', {a: (round(b) if isinstance(b, float) else b) for a, b in FB[-1].items()}, flush=True)
FBT = pd.DataFrame(FB); FBT.to_csv('tab_family_battery.csv', index=False)
OUT['family_battery'] = dict(rows=FB, P_UB_range=[float(FBT.P_UB_kW.min()), float(FBT.P_UB_kW.max())], E_UB_range=[float(FBT.E_UB_kWh.min()), float(FBT.E_UB_kWh.max())],
                             P_hist_range=[float(FBT.P_hist_kW.min()), float(FBT.P_hist_kW.max())], E_hist_range=[float(FBT.E_hist_kWh.min()), float(FBT.E_hist_kWh.max())],
                             P_ex_range=[float(FBT.P_UB_exhaustive_kW.min()), float(FBT.P_UB_exhaustive_kW.max())], E_ex_range=[float(FBT.E_UB_exhaustive_kWh.min()), float(FBT.E_UB_exhaustive_kWh.max())])

# ---------------- (D) proxy vs billed demand in the binding months ----------------
PK = pd.read_csv('peaks_monthly_checks.csv'); PK['month'] = PK.iloc[:, 0].astype(str)
PK = PK.dropna(subset=['billed_kW']); PK['dev_pct'] = (PK.ratio - 1)*100
s2 = WSUM['2.0']
bind = {'MW (exhaustive U_B, k = 2)': s2['P_setting_member']['MW_setting_day'][:7], 'MWh (exhaustive U_B, k = 2)': s2['E_setting_member']['MWh_setting_day'][:7]}
rec = requirement(L, 2.0*Ek); bind['MW (recorded events, k = 2)'] = mon[int(rec.argmax())]
bind['MWh (recorded events, k = 2)'] = mon[IDX[pd.Series(rec*DT_H).groupby(day).sum().idxmax()][0]]
BD = {}
for lab, m in bind.items():
    r = PK[PK.month == m]
    BD[lab] = dict(month=m, proxy_kW=float(r.Bpk.iloc[0]) if len(r) else None, billed_kW=float(r.billed_kW.iloc[0]) if len(r) else None,
                   proxy_minus_billed_pct=float(r.dev_pct.iloc[0]) if len(r) else None)
OUT['proxy_billed'] = dict(binding=BD, months=int(len(PK)), months_proxy_above=int((PK.ratio > 1).sum()), median_dev_pct=float(PK.dev_pct.median()),
                           largest_over_pct=float(PK.dev_pct.max()), largest_over_month=str(PK.loc[PK.dev_pct.idxmax(), 'month']),
                           largest_under_pct=float(PK.dev_pct.min()), largest_under_month=str(PK.loc[PK.dev_pct.idxmin(), 'month']))
print('(D)', json.dumps(OUT['proxy_billed'], indent=1, default=float), flush=True)
json.dump(OUT, open('results_a30.json', 'w'), indent=1, default=float)
print('done')

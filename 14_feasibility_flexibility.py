"""Step 14: PV-only peak-preservation feasibility boundary, asymptotic peak floor and minimum flexibility requirement
(six load-model families, zone-level balance, 42 analysis months, on-peak 09:00-22:00 on working days).

(A) For warming dT and PV scale k, the mean monthly 30-min on-peak net peak Dbar(k, dT) is compared with the present
    value D0 = Dbar(1, 0). k*_peak is the smallest k with Dbar <= D0 (grid 1-6, step 0.05) and
    F_peak(dT, k_max) = max(0, Dbar(k_max, dT) - D0) is the shortfall at the largest scale tested.
    Asymptotic floor: as k -> infinity, the import of a zone vanishes in every interval with PV output and equals the
    zone load where its PV output is zero, so
        D_inf(dT) = mean_m max_{t in on-peak(m)} sum_z L_zt(dT) 1[E_zt = 0].
    If D_inf(dT) > D0, proportional PV scaling of the present fleet cannot preserve the present mean peak at any size.
(B) Peak shaving needed to preserve (i) the present mean monthly peak (annual-average target) and (ii) every month's
    present peak (monthly cap): power (kW), energy per day (kWh), event duration (h), event days and timing.
(C) Virtual battery with causal threshold dispatch (discharges only the excess over a pre-set monthly cap, recharges
    off-peak), sized by bisection; compared with the daily-energy lower bound.
(D) What sets the monthly-cap requirement: requirement by month, share of the shaving energy in intervals with PV
    below 10 % of rated output and from 17:00, the binding interval, and a rerun with the pair-mean corrected import.
Outputs: results_a23.json, tab_feasibility.csv, tab_flexibility.csv, tab_bess.csv (figures: step 25)."""
import json, numpy as np, pandas as pd
src = open('09_import_multiplier.py', encoding='utf-8').read().split('yrs = len(set(pk.month))/12')[0]
exec(src)                                    # S, M, FAM, TN0, GAM, Tc0, KS, kstar, WL, WE, used, TFE
on = S.on.values.astype(bool); mon = S.month.astype(str).values; months = sorted(set(mon)); NM = len(months)
L0, E0 = S.L.values, S.E.values
day = S.index.normalize().values
DTS = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0]

def monthly_peaks(G):
    return pd.Series(G[on]*2).groupby(mon[on]).max()            # kW, 30-min average

D_month0 = monthly_peaks(L0 - used(L0, E0, WL, WE))                # present monthly peaks (measured)
D0 = float(D_month0.mean())

def load_dT(m, dT):
    if dT == 0: return L0.copy()
    X = S.copy(); X[TFE] = X[TFE] + dT
    return np.clip(L0 + m.predict(X) - m.predict(S), 0, None)

def pv(dT):
    return E0*(1 + GAM*(Tc0 + dT - 25))/(1 + GAM*(Tc0 - 25))

def floor(L):
    """Asymptotic peak floor: zone loads in intervals in which the zone has no PV output."""
    Lz = L[:, None]*WL; Ez = E0[:, None]*WE
    Ginf = (Lz*(Ez <= 0)).sum(axis=1)
    pk = pd.Series(Ginf[on]*2).groupby(mon[on]).max()
    t = pd.Series(np.where(on, Ginf, -1)).groupby(mon).idxmax()
    hours = S.index[t.values].hour + S.index[t.values].minute/60
    return float(pk.mean()), float(np.median(hours)), pk

OUT = {'D0': D0, 'families': {}}; FEAS = []; CURVES = {}
for name, f in FAM.items():
    m = f(TN0).fit(M); fam = {}
    for dT in DTS:
        L = load_dT(m, dT); Ek = pv(dT)
        Dbar = np.array([monthly_peaks(L - used(L, k*Ek, WL, WE)).mean() for k in KS])
        ok = np.where(Dbar <= D0)[0]
        kp = float(np.interp(D0, [Dbar[ok[0]], Dbar[ok[0]-1]], [KS[ok[0]], KS[ok[0]-1]])) if len(ok) and ok[0] > 0 else (float(KS[0]) if len(ok) else np.nan)
        Dinf, hinf, _ = floor(L)
        status = 'feasible within k <= 6' if not np.isnan(kp) else ('beyond k = 6 only' if Dinf <= D0 else 'not feasible at any k')
        row = dict(model=name, dT=dT, k_peak=kp, Dbar_k1=float(Dbar[0]), Dbar_k2=float(Dbar[np.argmin(abs(KS-2))]),
                   Dbar_k4=float(Dbar[np.argmin(abs(KS-4))]), Dbar_k6=float(Dbar[-1]), F_peak_k6=float(max(0, Dbar[-1] - D0)),
                   D_inf=Dinf, floor_margin=Dinf - D0, floor_hour_median=hinf, status=status)
        FEAS.append(row); fam[dT] = row
        if 'reference' in name: CURVES[dT] = Dbar
        print(name, dT, {k: (round(v, 2) if isinstance(v, float) else v) for k, v in row.items() if k not in ('model',)}, flush=True)
    OUT['families'][name] = fam
    if 'reference' in name: REF = m
F = pd.DataFrame(FEAS); F.to_csv('tab_feasibility.csv', index=False)

# ---------------- (B) minimum flexibility requirement (reference model and all families) ----------------
cap_month = D_month0                                                 # monthly-cap target: present peak of each month
def flexibility(G, target, caps=None, d0=None):
    Gk = G*2                                                         # kW
    caps = cap_month if caps is None else caps; d0 = D0 if d0 is None else d0
    if target == 'average':                                          # uniform power P lowers every monthly peak by P
        pk = monthly_peaks(G); P = max(0.0, pk.mean() - d0)
        cap = (pk - P).reindex(mon).values
    else:
        cap = caps.reindex(mon).values
    req = np.where(on, np.clip(Gk - cap, 0, None), 0.0)              # kW to shave in each on-peak interval
    P = float(req.max())
    if P <= 0:
        return dict(P_kW=0.0, E_day_max_kWh=0.0, E_day_mean_kWh=0.0, event_days=0.0, dur_max_h=0.0, start_med=np.nan, end_med=np.nan, max_consec_days=0), req
    e_day = pd.Series(req*0.5).groupby(day).sum(); e_day = e_day[e_day > 0]
    act = req > 0; runs = []; i = 0
    while i < len(act):                                              # contiguous events (same day)
        if act[i]:
            j = i
            while j + 1 < len(act) and act[j + 1] and day[j + 1] == day[i]: j += 1
            runs.append((i, j)); i = j + 1
        else: i += 1
    st = [S.index[a].hour + S.index[a].minute/60 - 0.5 for a, b in runs]; en = [S.index[b].hour + S.index[b].minute/60 for a, b in runs]
    dur = [(b - a + 1)*0.5 for a, b in runs]
    d = pd.to_datetime(sorted(set(e_day.index))); consec = best = 1
    for x, y in zip(d[:-1], d[1:]):
        consec = consec + 1 if (y - x).days <= 3 and np.busday_count(x.date(), y.date()) <= 1 else 1   # next working day
        best = max(best, consec)
    yrs = NM/12
    return dict(P_kW=P, E_day_max_kWh=float(e_day.max()), E_day_mean_kWh=float(e_day.mean()), event_days=float(len(e_day)/yrs),
                dur_max_h=float(max(dur)), start_med=float(np.median(st)), end_med=float(np.median(en)), max_consec_days=int(best)), req

FLEX = []; REQ = {}
KF = [1.0, 1.5, 2.0, 3.0, 4.0]; DF = [0.0, 1.0, 2.0, 3.0]
for name, f in FAM.items():
    m = REF if 'reference' in name else f(TN0).fit(M)
    for dT in DF:
        L = load_dT(m, dT); Ek = pv(dT)
        for k in KF:
            G = L - used(L, k*Ek, WL, WE)
            for target in ('average', 'monthly'):
                r, req = flexibility(G, target)
                FLEX.append(dict(model=name, dT=dT, k=k, target=target, **r))
                if 'reference' in name: REQ[(dT, k, target)] = req
    print('flexibility done', name, flush=True)
FX = pd.DataFrame(FLEX); FX.to_csv('tab_flexibility.csv', index=False)

# flexibility surface (reference model): minimum power for the monthly cap and the annual-average target
KG = np.round(np.arange(1.0, 6.001, 0.25), 2); DG = DTS
SURF = {t: np.zeros((len(DG), len(KG))) for t in ('average', 'monthly')}
DAYS = {t: np.zeros((len(DG), len(KG))) for t in ('average', 'monthly')}
for i, dT in enumerate(DG):
    L = load_dT(REF, dT); Ek = pv(dT)
    for j, k in enumerate(KG):
        G = L - used(L, k*Ek, WL, WE)
        for t in SURF:
            r = flexibility(G, t)[0]; SURF[t][i, j] = r['P_kW']; DAYS[t][i, j] = r['event_days']
# family range of the minimum shaving power on the fine k grid (monthly cap and annual-average target)
FAMSURF = {}
for name, f in FAM.items():
    m = REF if 'reference' in name else f(TN0).fit(M)
    for dT in (1.0, 2.0, 3.0):
        L = load_dT(m, dT); Ek = pv(dT)
        FAMSURF[(name, dT)] = {t: [flexibility(L - used(L, k*Ek, WL, WE), t)[0]['P_kW'] for k in KG] for t in ('average', 'monthly')}
print('family surfaces done', flush=True)

# ---------------- (D) what sets the monthly-cap requirement (reference model) ----------------
RATED = 2513.28                                                      # kWp
hr = (S.index.hour + S.index.minute/60).values                       # interval start
def drivers(L, Ek, k, req):
    e = req*0.5; pm = pd.Series(req).groupby(mon).max().sort_values(ascending=False); pm = pm[pm > 0]
    low = Ek*2 < 0.1*RATED                                           # PV below 10 % of the rated output (independent of k)
    i = int(np.argmax(req)); t = S.index[i]
    return dict(n_months=int(len(pm)), P_month=[float(v) for v in pm.values], P_month_median=float(pm.median()) if len(pm) else 0.0,
                share_E_lowPV_pct=float(e[low].sum()/e.sum()*100) if e.sum() else np.nan,
                share_E_from17_pct=float(e[hr >= 17].sum()/e.sum()*100) if e.sum() else np.nan,
                worst=dict(time=str(t), L_kW=float(L[i]*2), PV_kW=float(k*Ek[i]*2), PV_prev_kW=float(k*Ek[i-1]*2),
                           cap_kW=float(cap_month.loc[mon[i]]), req_kW=float(req[i])))
DRV = {}; PROF = {}
for dT in (1.0, 2.0, 3.0):
    L = load_dT(REF, dT); Ek = pv(dT)
    for k in (1.0, 2.0, 4.0):
        req = REQ[(dT, k, 'monthly')]
        if req.max() > 0: DRV[f'{dT}_{k}'] = drivers(L, Ek, k, req)
        if dT == 2.0 and k in (1.0, 2.0, 4.0):                       # profile of the day with the largest requirement at k = 2
            PROF[k] = dict(L=L, E=k*Ek, G=L - used(L, k*Ek, WL, WE))
print(json.dumps({a: {b: c for b, c in v.items() if b != 'P_month'} for a, v in DRV.items()}, indent=0, default=float), flush=True)
iw = int(np.argmax(REQ[(2.0, 2.0, 'monthly')])); dsel = S.index[iw].normalize()
sel = (S.index.normalize() == dsel)
PROFILE = dict(day=str(dsel.date()), hour=hr[sel].tolist(), cap=float(cap_month.loc[mon[iw]]),
               **{f'{v}_k{k:g}': (PROF[k][v][sel]*2).tolist() for k in PROF for v in ('L', 'E', 'G')})

# counter-misallocation sensitivity: pair-mean corrected import (as in step 13), caps from the corrected present series
def pair_mean(s):
    s = s.copy(); p1, n1, p2, n2 = s.shift(1), s.shift(-1), s.shift(2), s.shift(-2)
    a = (s > 1.2*np.fmax(p2, n1)) & (p1 < 0.8*p2); b = (s > 1.2*np.fmax(p1, n2)) & (n1 < 0.8*n2)
    v = s.values.copy(); idx = np.arange(len(s))
    for i in idx[a.values]: m_ = (v[i - 1] + v[i])/2; v[i - 1] = v[i] = m_
    for i in idx[b.values & ~a.values]:
        if i + 1 < len(v): m_ = (v[i] + v[i + 1])/2; v[i] = v[i + 1] = m_
    return pd.Series(v, index=s.index)
H = pd.read_pickle('hosp.pkl'); Lc = (H.E + pair_mean(H.B) - H.X).reindex(S.index).values
caps_c = monthly_peaks(Lc - used(Lc, E0, WL, WE)); d0c = float(caps_c.mean())
f0 = REF.predict(S); CLEAN = []
for dT in (2.0, 3.0):
    X = S.copy(); X[TFE] = X[TFE] + dT; Ld = np.clip(Lc + REF.predict(X) - f0, 0, None); Ek = pv(dT)
    for k in (1.0, 2.0, 4.0):
        G = Ld - used(Ld, k*Ek, WL, WE)
        for t in ('average', 'monthly'):
            r = flexibility(G, t, caps_c, d0c)[0]; CLEAN.append(dict(dT=dT, k=k, target=t, P_kW=r['P_kW'], E_day_max_kWh=r['E_day_max_kWh'], event_days=r['event_days']))
print(pd.DataFrame(CLEAN).round(1).to_string(), flush=True)

# ---------------- (C) virtual battery, causal threshold dispatch (reference model) ----------------
ETA = 0.90; ec = ed = np.sqrt(ETA)
def battery_ok(req, PB, EB):
    """Discharge exactly the required excess when it is <= PB (causal: needs only the present load and the pre-set cap);
    recharge in off-peak intervals at <= PB. Returns unmet energy (kWh)."""
    soc = EB; unmet = 0.0
    for i in range(len(req)):
        if req[i] > 0:
            d = min(req[i], PB)*0.5                                  # kWh delivered
            need = d/ed
            if need > soc: d = soc*ed; need = soc
            soc -= need; unmet += req[i]*0.5 - d
        elif not on[i]:
            soc = min(EB, soc + PB*0.5*ec)
    return unmet

BESS = []
for (dT, k, target), req in REQ.items():
    if target != 'monthly' or k not in (1.0, 2.0, 4.0): continue
    PB = float(req.max())
    if PB <= 0:
        BESS.append(dict(dT=dT, k=k, P_B_kW=0.0, E_B_kWh=0.0, E_lower_kWh=0.0)); continue
    e_day = pd.Series(req*0.5).groupby(day).sum().max()/ed            # lower bound: largest daily need, full nightly recharge
    lo, hi = 0.0, max(10.0, 4*e_day)
    while battery_ok(req, PB, hi) > 1e-6: hi *= 2
    for _ in range(40):
        mid = (lo + hi)/2
        lo, hi = (lo, mid) if battery_ok(req, PB, mid) <= 1e-6 else (mid, hi)
    BESS.append(dict(dT=dT, k=k, P_B_kW=PB, E_B_kWh=float(hi), E_lower_kWh=float(e_day), duration_h=float(hi/PB)))
BS = pd.DataFrame(BESS); BS.to_csv('tab_bess.csv', index=False); print(BS.round(1).to_string())

OUT['feasibility'] = FEAS; OUT['flexibility'] = FLEX; OUT['bess'] = BESS
OUT['curves_reference'] = dict(k=KS.tolist(), **{str(d): CURVES[d].tolist() for d in DTS})
OUT['surface'] = {t: dict(k=KG.tolist(), dT=DG, P=SURF[t].tolist(), event_days=DAYS[t].tolist()) for t in SURF}
OUT['family_surface'] = {f'{n}|{d}': v for (n, d), v in FAMSURF.items()}
OUT['drivers'] = DRV; OUT['profile_dT2'] = PROFILE
OUT['counter_corrected'] = dict(D0=d0c, rows=CLEAN)
json.dump(OUT, open('results_a23.json', 'w'), indent=1, default=float); print('done')

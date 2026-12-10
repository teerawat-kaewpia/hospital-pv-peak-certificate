"""Step 15: robustness of the minimum flexibility requirement to PV dropouts more severe than those recorded, and
sensitivity of the storage size to the battery assumptions (reference model, zone-level balance, monthly cap).

(A) Design dropout events. In every analysis month, the working day with the highest on-peak gross load (n = 1), or
    the three consecutive working days with the highest summed on-peak load (n = 3), receive a PV dropout: the PV
    output of all zones is multiplied by (1 - d) for D hours. Depth d = 0.5, 0.75, 0.9, 1.0; duration D = 1-4 h; the
    start is placed, day by day, at the half hour between 11:00 and 18:00 that maximises the excess over the monthly
    cap (worst case). For each case: required power P_B and energy E_B (causal threshold dispatch, as in step 14) and
    the performance of the battery sized on the recorded data: months with an unmet cap, largest exceedance, unmet
    energy.
(B) Battery assumptions (+2 degC, k = 2 and 4; recorded data and one stress case): charging power limited to 0.5 or
    0.25 P_B, 20 % reserve (usable 80 %), initial state of charge 50 %, charging only from curtailed PV surplus.
Outputs: results_a25.json, tab_dropout_stress.csv, tab_battery_variants.csv."""
import json, numpy as np, pandas as pd
src = open('09_import_multiplier.py', encoding='utf-8').read().split('yrs = len(set(pk.month))/12')[0]
exec(src)                                    # S, M, FAM, TN0, GAM, Tc0, KS, WL, WE, used, TFE
on = S.on.values.astype(bool); mon = S.month.astype(str).values
L0, E0 = S.L.values, S.E.values
day = S.index.normalize().values; hr = (S.index.hour + S.index.minute/60).values
ETA = 0.90; ec = ed = np.sqrt(ETA); DT_H = 0.5

def monthly_peaks(G):
    return pd.Series(G[on]*2).groupby(mon[on]).max()
CAP = monthly_peaks(L0 - used(L0, E0, WL, WE)); capv = CAP.reindex(mon).values     # present monthly peaks (kW)
REF = FAM['GBM, monotone (reference)'](TN0).fit(M); F0 = REF.predict(S)
def load_dT(dT):
    X = S.copy(); X[TFE] = X[TFE] + dT
    return np.clip(L0 + REF.predict(X) - F0, 0, None)
def pv(dT):
    return E0*(1 + GAM*(Tc0 + dT - 25))/(1 + GAM*(Tc0 - 25))
def requirement(L, Ek):
    G = L - used(L, Ek, WL, WE)
    return np.where(on, np.clip(G*2 - capv, 0, None), 0.0)

# working days and design days
wd = pd.DataFrame({'day': day, 'm': mon, 'on': on})
def design_days(L, n):
    d = pd.DataFrame({'day': day[on], 'm': mon[on], 'L': L[on]*2}).groupby(['m', 'day']).L.max().reset_index()
    out = []
    for m, g in d.groupby('m'):
        g = g.sort_values('day').reset_index(drop=True)
        if n == 1:
            out.append([g.loc[g.L.idxmax(), 'day']])
        else:
            s = g.L.rolling(n).sum(); i = int(s.idxmax()); out.append(list(g.day.iloc[i - n + 1:i + 1]))
    return out
IDX = {d: np.where(day == d)[0] for d in np.unique(day)}
STARTS = np.arange(11.0, 18.01, 0.5)

def stressed_pv(L, Ek, k, depth, dur, groups):
    E = k*Ek.copy()
    for g in groups:
        for d in g:
            ii = IDX[d]; best, bs = -1.0, None
            for s in STARTS:
                win = (hr[ii] >= s) & (hr[ii] < s + dur)
                e = E[ii].copy(); e[win] *= (1 - depth)
                ex = np.clip((L[ii] - used(L[ii], e, WL[ii], WE[ii]))*2 - capv[ii], 0, None)*on[ii]
                score = ex.max() + 1e-3*ex.sum()
                if score > best: best, bs = score, win
            E[ii[bs]] *= (1 - depth)
    return E

def simulate(req, PB, EB, rate=1.0, soc0=1.0, usable=1.0, surplus=None):
    """Threshold dispatch; returns the unmet power (kW) per interval. Charging: off-peak from the grid at <= rate*PB,
    or (surplus given) from curtailed PV surplus in any interval. Usable energy = usable*EB."""
    lo = (1 - usable)*EB; soc = lo + soc0*(EB - lo); unmet = np.zeros(len(req)); cmax = rate*PB*DT_H
    for i in range(len(req)):
        q = req[i]
        if q > 0:
            dlv = min(q, PB)*DT_H; need = dlv/ed
            if need > soc - lo: need = max(soc - lo, 0.0); dlv = need*ed
            soc -= need; unmet[i] = q - dlv/DT_H
        elif surplus is None:
            if not on[i]: soc = min(EB, soc + cmax*ec)
        elif surplus[i] > 0:
            soc = min(EB, soc + min(cmax, surplus[i]*DT_H)*ec)        # surplus in kW
    return unmet

def size(req, rate=1.0, soc0=1.0, usable=1.0, surplus=None, emax=50000.0):
    PB = float(req.max())
    if PB <= 0: return 0.0, 0.0
    ok = lambda e: simulate(req, PB, e, rate, soc0, usable, surplus).max() <= 1e-6
    e_low = pd.Series(req*DT_H).groupby(day).sum().max()/ed/usable
    if ok(e_low): return PB, float(e_low)
    if not ok(emax): return PB, float('inf')
    lo, hi = e_low, emax
    for _ in range(30):
        mid = (lo + hi)/2; lo, hi = (lo, mid) if ok(mid) else (mid, hi)
    return PB, float(hi)

def performance(req, PB, EB):
    u = simulate(req, PB, EB); um = pd.Series(u).groupby(mon).max()
    return dict(months_unmet=int((um > 1e-6).sum()), max_exceed_kW=float(u.max()), unmet_kWh=float(u.sum()*DT_H))

ROWS = []; BASE = {}
for dT in (2.0, 3.0):
    L = load_dT(dT); Ek = pv(dT); groups = {n: design_days(L, n) for n in (1, 3)}
    for k in (1.0, 2.0, 4.0, 6.0):
        rq0 = requirement(L, k*Ek); P0, E0B = size(rq0); BASE[(dT, k)] = (P0, E0B)
        ROWS.append(dict(dT=dT, k=k, n=0, depth=0.0, dur_h=0.0, P_B_kW=P0, E_B_kWh=E0B, months_unmet=0, max_exceed_kW=0.0, unmet_kWh=0.0))
        for n in (1, 3):
            for depth in (0.5, 0.75, 0.9, 1.0):
                for dur in (1.0, 2.0, 3.0, 4.0):
                    if n == 3 and dur not in (3.0,): continue
                    E = stressed_pv(L, Ek, k, depth, dur, groups[n])
                    rq = np.where(on, np.clip((L - used(L, E, WL, WE))*2 - capv, 0, None), 0.0)
                    P, EB = size(rq); perf = performance(rq, P0, E0B)
                    ROWS.append(dict(dT=dT, k=k, n=n, depth=depth, dur_h=dur, P_B_kW=P, E_B_kWh=EB, **perf))
            print(dT, k, n, 'done', flush=True)
T = pd.DataFrame(ROWS); T.to_csv('tab_dropout_stress.csv', index=False)
print(T[(T.n <= 1) & (T.dur_h.isin([0, 3]))].round(1).to_string(), flush=True)

# (B) battery assumptions
VAR = [('Reference: grid charging off-peak at P_B, usable 100 %, full at start', dict()),
       ('Charging power 0.5 P_B', dict(rate=0.5)),
       ('Charging power 0.25 P_B', dict(rate=0.25)),
       ('Usable capacity 80 % (20 % reserve)', dict(usable=0.8)),
       ('Initial state of charge 50 %', dict(soc0=0.5)),
       ('Charging only from curtailed PV surplus', dict(surplus=True)),
       ('Charging power 0.25 P_B and usable capacity 80 %', dict(rate=0.25, usable=0.8))]
VR = []
dT = 2.0; L = load_dT(dT); Ek = pv(dT); g3 = design_days(L, 3)
for k in (2.0, 4.0):
    sur = (k*Ek - used(L, k*Ek, WL, WE))*2                               # curtailed PV surplus (kW)
    cases = {'recorded': requirement(L, k*Ek)}
    E = stressed_pv(L, Ek, k, 0.9, 3.0, g3); cases['dropout d = 0.9, 3 h, 3 days'] = np.where(on, np.clip((L - used(L, E, WL, WE))*2 - capv, 0, None), 0.0)
    for cname, rq in cases.items():
        for vname, kw in VAR:
            kw = dict(kw)
            if kw.get('surplus'): kw['surplus'] = sur
            P, EB = size(rq, **kw)
            VR.append(dict(dT=dT, k=k, case=cname, variant=vname, P_B_kW=P, E_B_kWh=EB))
            print(k, cname, vname, round(P), EB if EB == float('inf') else round(EB), flush=True)
V = pd.DataFrame(VR); V.to_csv('tab_battery_variants.csv', index=False)
json.dump(dict(stress=ROWS, variants=VR, note='E_B = inf: requirement cannot be met with this charging rule'),
          open('results_a25.json', 'w'), indent=1, default=float)
print('done')

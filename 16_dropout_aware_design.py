"""Step 16: dropout-aware PV-BESS design rule compared with historical sizing (scenario-based adequacy, reference
model, zone-level balance, monthly cap on the 30-min on-peak proxy).

(A) Grid dT = 0-3 degC, k = 1, 2, 4, 6, design dropouts d = 0.5-1.0, D = 1-4 h (one event on the working day with the
    highest on-peak load of every month, worst start; as in step 15). For each case: dropout-aware size (P*, E*), the
    historical size (P_h, E_h; recorded data), oversizing ratios P*/P_h and E*/E_h, and the adequacy of the historical
    battery: months with the cap exceeded, largest exceedance (kW), unserved shaving energy (kWh).
(B) Closed-form design rule fitted to (A):
        P_rule = max(P_h, Pi(dT) - (1 - d) k E_b),   E_rule = max(E_h, P_rule (tau0 + tau1 D)) where the dropout term binds,
    otherwise E_h. Pi(dT) is the requirement for a complete dropout (independent of k and D), E_b the smallest present-fleet
    PV output removed in the binding interval and (tau0, tau1) the upper envelope of E*/P_rule, so that the rule never
    undersizes within the tested grid; its oversizing and the adequacy of the rule-sized battery are reported.
(C) Cross-adequacy map (+2 degC, k = 2 and 4): batteries sized for each design (d, D), and the historical battery,
    operated on every test (d, D); months with the cap exceeded.
(D) Electrical placement (+2 degC, k = 2 and 4; recorded data and the 3-day, 90 %, 3-h stress case of step 15):
    battery on the hospital bus behind the revenue meter (discharge up to the hospital import; grid charging off-peak,
    or charging from the curtailed PV surplus of all zones, which requires the zero-export controls to admit battery
    charging: hypothetical aggregation), or battery in zone 1 behind its portal meter (discharge up to the zone-1
    import; grid charging off-peak, or charging from the zone-1 surplus only).
(E) Historical versus dropout-aware sizing for the design event d = 0.9, D = 3 h at every dT (k = 2 and 4), tested on the
    design event and on a complete 3-h loss.
Outputs: results_a26.json, tab_design_rule.csv, tab_adequacy_map.csv, tab_placement.csv, tab_hist_vs_aware.csv."""
import json, numpy as np, pandas as pd
src = open('15_extreme_dropout_stress.py', encoding='utf-8').read().split('ROWS = []; BASE = {}')[0]
exec(src)        # setup and functions of step 15: load_dT, pv, requirement, design_days, stressed_pv, simulate, size, ...

def stressed_req(L, E):
    return np.where(on, np.clip((L - used(L, E, WL, WE))*2 - capv, 0, None), 0.0)
def perf(req, PB, EB):
    if PB <= 0 or EB <= 0:
        u = req.copy()
    else:
        u = simulate(req, PB, EB)
    um = pd.Series(u).groupby(mon).max()
    return dict(months=int((um > 1e-6).sum()), max_exceed_kW=float(u.max()), unserved_kWh=float(u.sum()*DT_H))

DEP = (0.5, 0.75, 0.9, 1.0); DUR = (1.0, 2.0, 3.0, 4.0); KK = (1.0, 2.0, 4.0, 6.0); DTS = (0.0, 1.0, 2.0, 3.0)
ROWS = []; HIST = {}; REQS = {}
for dT in DTS:
    L = load_dT(dT); Ek = pv(dT); g1 = design_days(L, 1)
    for k in KK:
        rh = requirement(L, k*Ek); Ph, Eh = size(rh); HIST[(dT, k)] = (Ph, Eh)
        for d in DEP:
            for D in DUR:
                rq = stressed_req(L, stressed_pv(L, Ek, k, d, D, g1)); P, E = size(rq)
                if dT == 2.0 and k in (2.0, 4.0): REQS[(k, d, D)] = rq
                ROWS.append(dict(dT=dT, k=k, depth=d, dur_h=D, P_star=P, E_star=E, P_hist=Ph, E_hist=Eh,
                                 P_ratio=P/Ph if Ph > 0 else np.inf, E_ratio=E/Eh if Eh > 0 else np.inf,
                                 **{f'hist_{a}': b for a, b in perf(rq, Ph, Eh).items()}))
        print(dT, k, 'done', flush=True)
T = pd.DataFrame(ROWS)

# (B) conservative design rule (screening envelope over the tested grid)
PI = T[T.depth == 1.0].groupby('dT').P_star.mean()                    # complete dropout: independent of k and D
part = T[(T.depth < 1.0) & (T.P_star > T.P_hist + 1)]
implied = (PI.reindex(part.dT).values - part.P_star)/((1 - part.depth)*part.k)
EB_MIN = float(implied.min())                                        # smallest removed PV output: never under-predicts P
term = PI.reindex(T.dT).values - (1 - T.depth)*T.k*EB_MIN
T['P_rule'] = np.maximum(T.P_hist, term); T['dropout_binds'] = term > T.P_hist
b = T[T.dropout_binds & (T.P_star > 0)]; ratio = b.E_star/b.P_rule
mx = ratio.groupby(b.dur_h).max(); tau1 = float(np.polyfit(mx.index, mx.values, 1)[0])
tau0 = float((ratio - tau1*b.dur_h).max())                           # upper envelope
md = np.polyfit(b.dur_h, ratio, 1); tau_c = (float(md[1]), float(md[0]))   # central fit, for reference
T['E_rule'] = np.where(T.dropout_binds, np.maximum(T.E_hist, T.P_rule*(tau0 + tau1*T.dur_h)), T.E_hist)
T['P_over_pct'] = np.where(T.P_star > 0, (T.P_rule/T.P_star - 1)*100, np.nan)
T['E_over_pct'] = np.where(T.E_star > 0, (T.E_rule/T.E_star - 1)*100, np.nan)
RULE = dict(Pi=PI.to_dict(), E_b=EB_MIN, tau0=tau0, tau1=tau1, tau_central=tau_c,
            P_over_pct=dict(median=float(T.P_over_pct.median()), min=float(T.P_over_pct.min()), max=float(T.P_over_pct.max())),
            E_over_pct=dict(median=float(T.E_over_pct.median()), min=float(T.E_over_pct.min()), max=float(T.E_over_pct.max())),
            P_independent_of_D=bool(T.groupby(['dT', 'k', 'depth']).P_star.nunique().max() == 1))# adequacy of the rule-sized battery on its own scenario
ad = []
for i, row in T.iterrows():
    L = load_dT(row.dT); Ek = pv(row.dT)
    rq = stressed_req(L, stressed_pv(L, Ek, row.k, row.depth, row.dur_h, design_days(L, 1)))
    p = perf(rq, row.P_rule, row.E_rule) if row.P_star > 0 else dict(months=0); ad.append(p['months'])
T['rule_months_exceeded'] = ad
RULE['rule_cases_inadequate'] = int((T.rule_months_exceeded > 0).sum()); RULE['n_cases'] = int(len(T))
RULE['rule_max_months_exceeded'] = int(T.rule_months_exceeded.max())
T.to_csv('tab_design_rule.csv', index=False); print(json.dumps(RULE, indent=1, default=float), flush=True)

# (C) cross-adequacy map
MAP = []
for k in (2.0, 4.0):
    designs = [('historical', 0.0, 0.0, *HIST[(2.0, k)])]
    for d in DEP:
        for D in DUR:
            row = T[(T.dT == 2.0) & (T.k == k) & (T.depth == d) & (T.dur_h == D)].iloc[0]
            designs.append((f'd={d:g}, D={D:g} h', d, D, row.P_star, row.E_star))
    for name, dd, DD, P, E in designs:
        for d in DEP:
            for D in DUR:
                p = perf(REQS[(k, d, D)], P, E)
                MAP.append(dict(k=k, design=name, design_d=dd, design_D=DD, P=P, E=E, test_d=d, test_D=D, **p))
    print('map', k, flush=True)
MP = pd.DataFrame(MAP); MP.to_csv('tab_adequacy_map.csv', index=False)

# (D) electrical placement
def simulate_cap(req, PB, EB, dcap, surplus=None):
    soc = EB; unmet = np.zeros(len(req)); cmax = PB*DT_H
    for i in range(len(req)):
        q = req[i]
        if q > 0:
            dlv = min(q, PB, dcap[i])*DT_H; need = dlv/ed
            if need > soc: need = soc; dlv = need*ed
            soc -= need; unmet[i] = q - dlv/DT_H
        elif surplus is None:
            if not on[i]: soc = min(EB, soc + cmax*ec)
        elif surplus[i] > 0:
            soc = min(EB, soc + min(cmax, surplus[i]*DT_H)*ec)
    return unmet
def size_cap(req, dcap, surplus=None, emax=50000.0):
    lim = np.minimum(req, dcap); PB = float(lim.max()); short = req - lim
    infeasible = dict(intervals=int((short > 1e-6).sum()), months=int((pd.Series(short).groupby(mon).max() > 1e-6).sum()), max_kW=float(short.max()))
    ok = lambda e: (simulate_cap(req, PB, e, dcap, surplus) - short).max() <= 1e-6
    e_low = pd.Series(lim*DT_H).groupby(day).sum().max()/ed
    if ok(e_low): return PB, float(e_low), infeasible
    if not ok(emax): return PB, float('inf'), infeasible
    lo, hi = e_low, emax
    for _ in range(30):
        mid = (lo + hi)/2; lo, hi = (lo, mid) if ok(mid) else (mid, hi)
    return PB, float(hi), infeasible
PL = []
dT = 2.0; L = load_dT(dT); Ek = pv(dT); g3 = design_days(L, 3)
for k in (2.0, 4.0):
    for case in ('recorded', 'stress'):
        E = k*Ek if case == 'recorded' else stressed_pv(L, Ek, k, 0.9, 3.0, g3)
        rq = stressed_req(L, E)
        Lz = L[:, None]*WL; Ez = E[:, None]*WE
        Bz = np.clip(Lz - Ez, 0, None)*2; Sz = np.clip(Ez - Lz, 0, None)*2          # kW
        hosp = Bz.sum(axis=1); z1 = Bz[:, 0]
        for name, dcap, sur in [('Hospital bus, grid charging off-peak', hosp, None),
                                ('Hospital bus, charging from curtailed PV of all zones (hypothetical aggregation)', hosp, Sz.sum(axis=1)),
                                ('Zone 1, grid charging off-peak', z1, None),
                                ('Zone 1, charging from zone-1 curtailed PV only', z1, Sz[:, 0])]:
            P, EB, inf_ = size_cap(rq, dcap, sur)
            PL.append(dict(k=k, case=case, placement=name, P_B_kW=P, E_B_kWh=EB, short_intervals=inf_['intervals'],
                           short_months=inf_['months'], short_max_kW=inf_['max_kW']))
            print(k, case, name, round(P), EB, inf_, flush=True)
PLT = pd.DataFrame(PL); PLT.to_csv('tab_placement.csv', index=False)
# (E) historical versus dropout-aware sizing (design event d = 0.9, D = 3 h), tested on the design event and a complete loss
CMP = []
for dT in DTS:
    L = load_dT(dT); Ek = pv(dT); g1 = design_days(L, 1)
    for k in (2.0, 4.0):
        Ph, Eh = HIST[(dT, k)]; row = T[(T.dT == dT) & (T.k == k) & (T.depth == 0.9) & (T.dur_h == 3.0)].iloc[0]
        rec = dict(dT=dT, k=k, P_hist=Ph, E_hist=Eh, P_aware=row.P_star, E_aware=row.E_star,
                   P_ratio=row.P_star/Ph if Ph > 0 else np.inf, E_ratio=row.E_star/Eh if Eh > 0 else np.inf)
        for tname, d in (('design', 0.9), ('complete', 1.0)):
            rq = stressed_req(L, stressed_pv(L, Ek, k, d, 3.0, g1))
            for sname, P, E in (('hist', Ph, Eh), ('aware', row.P_star, row.E_star)):
                for a, v in perf(rq, P, E).items(): rec[f'{sname}_{tname}_{a}'] = v
        CMP.append(rec); print('cmp', dT, k, flush=True)
CM = pd.DataFrame(CMP); CM.to_csv('tab_hist_vs_aware.csv', index=False); print(CM.round(1).to_string(), flush=True)
json.dump(dict(rule=RULE, grid=T.to_dict('records'), map=MAP, placement=PL, comparison=CMP), open('results_a26.json', 'w'), indent=1, default=float)
print('done')

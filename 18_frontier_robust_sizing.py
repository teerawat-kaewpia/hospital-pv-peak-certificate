"""Step 18: planning frontier (reference model, zone-level balance, monthly cap on the 30-min on-peak proxy).

(A) Monthly PV-only feasibility. For warming dT and PV scale k, D_m(k, dT) is the on-peak 30-min net peak of month m and
    C_m the present peak of that month (the monthly cap). The monthly floor for k -> infinity is
        D_m,inf(dT; theta) = max_{t in on(m)} sum_z L_zt(dT) 1[E_zt <= theta P_z dt],
    with theta = 0 (the mathematical limit of Eq. 13) and theta = 1 % and 5 % of the zone rating (conservative
    sensitivity: intervals with very low PV treated as if PV were absent, here and in the finite-PV curves). Margin
    M_m = C_m - D_m,inf;
    k_m^crit = smallest k in [1, 6] (step 0.05) with D_m(k) <= C_m. Status: PV-feasible (k_m^crit found),
    PV-limited (no k <= 6 but M_m > 0), PV-infeasible (M_m < 0), boundary (M_m = 0 within 0.5 kW).
(B) Robust sizing and margin calibration. (i) Robust battery for uncertainty sets of design dropouts (single-day and
    three-day events): U_A = {d <= 0.90, D <= 3 h}, U_B = {d <= 1.00, D <= 4 h}; P_B, E_B = maxima over the set,
    then checked by simulation on every member. Comparison with historical, dropout-aware (d = 0.90, D = 3 h) and
    rule-based sizing at +2 degC, k = 2 and 4. (ii) Margin alpha = 0-25 % on the rule power, calibrated on the
    held-out set of step 17 (results_a27.json), then validated on a new independent set never used before:
    dT = 0.25, 1.25, 2.75 degC; k = 1.25, 2.5, 4.5; d = 0.55, 0.70, 0.85, 0.97; D = 1.5, 3.0 h (whole 30-min intervals);
    events on the working day with the second-highest on-peak gross-load maximum of each month or on the two consecutive
    working days with the highest summed load.
(C) PV-battery trade-off: for dT = 1, 2, 3 degC and k = 1-6, battery power and energy for the recorded events and for
    design dropouts (d = 0.90 and 1.00, D = 3 h), annual grid import, curtailment, days with shaving, and the
    dimensionless ratios phi_PV = k P_STC / gross peak, phi_flex = P_B / gross peak, tau_B = E_B / P_B.
(D) Grid charging of the reference battery: annual charging energy, losses and off-peak energy cost.
Outputs: results_a28.json, tab_monthly_feasibility.csv, tab_robust_sizing.csv, tab_margin_validation.csv, tab_frontier.csv."""
import json, numpy as np, pandas as pd
src = open('15_extreme_dropout_stress.py', encoding='utf-8').read().split('ROWS = []; BASE = {}')[0]
exec(src)     # S, M, FAM, WL, WE, used, on, mon, day, hr, capv, CAP, REF, load_dT, pv, requirement, design_days, IDX, stressed_pv, simulate, size
RATED = 2513.28; ZKWP = np.array([2256.24, 207.06, 49.98])
RULE = json.load(open('results_a26.json', encoding='utf-8'))['rule']
PI = pd.Series({float(a): b for a, b in RULE['Pi'].items()}).sort_index()
KS6 = np.round(np.arange(1.0, 6.0001, 0.05), 2)

def monthly_net_peaks(L, E):
    G = L - used(L, E, WL, WE)
    return pd.Series(G[on]*2).groupby(mon[on]).max()
def stressed_req(L, E):
    return np.where(on, np.clip((L - used(L, E, WL, WE))*2 - capv, 0, None), 0.0)
def perf(req, PB, EB):
    u = req.copy() if (PB <= 0 or EB <= 0) else simulate(req, PB, EB)
    um = pd.Series(u).groupby(mon).max()
    return dict(months=int((um > 1e-6).sum()), max_exceed_kW=float(u.max()), unserved_kWh=float(u.sum()*DT_H))

# ---------------- (A) monthly feasibility ----------------
MF = []; AVG = []
for dT in (0.0, 1.0, 2.0, 3.0):
    L = load_dT(dT); Ek = pv(dT); Lz = L[:, None]*WL; Ez0 = E0[:, None]*WE; Ezk = Ek[:, None]*WE
    for th in (0.0, 0.01, 0.05):
        lim = th*ZKWP*DT_H                                            # kWh per interval and zone
        keep = Ez0 > lim + 1e-9                                       # intervals in which the zone counts as producing
        # finite-PV curves with the same threshold: PV at or below theta is treated as absent at every scale k
        # (theta = 0 reproduces the zone-level balance of service.py exactly)
        peaks = {k: pd.Series(np.clip(Lz - k*Ezk*keep, 0, None).sum(axis=1)[on]*2).groupby(mon[on]).max() for k in KS6}
        Ginf = (Lz*(~keep)).sum(axis=1)
        Dinf = pd.Series(Ginf[on]*2).groupby(mon[on]).max()
        AVG.append(dict(dT=dT, theta=th, D_inf_mean=float(Dinf.mean()), D0=float(CAP.mean()), margin_mean=float(CAP.mean() - Dinf.mean())))
        for m in CAP.index:
            kc = next((k for k in KS6 if peaks[k][m] <= CAP[m] + 1e-6), np.nan)
            marg = float(CAP[m] - Dinf[m])
            # floor above the cap: no PV scale can hold it; floor below: a large enough scale can; floor equal to the cap
            # (within 0.5 kW): boundary case, reported separately
            status = 'PV-feasible' if kc == kc else ('PV-limited' if marg > 0.5 else ('PV-infeasible' if marg < -0.5 else 'boundary'))
            MF.append(dict(dT=dT, theta=th, month=m, cap_kW=float(CAP[m]), D_inf_kW=float(Dinf[m]), margin_kW=marg, k_crit=kc, status=status))
    print('monthly feasibility', dT, flush=True)
MFT = pd.DataFrame(MF); MFT.to_csv('tab_monthly_feasibility.csv', index=False)
SUMA = MFT.groupby(['dT', 'theta']).status.value_counts().unstack(fill_value=0).reset_index()
print(SUMA.to_string(), '\n', pd.DataFrame(AVG).round(1).to_string(), flush=True)

# ---------------- (B) robust sizing ----------------
def stress_set(L, Ek, k, members):
    out = []
    for (d, D, n) in members:
        g = design_days(L, n)
        out.append(((d, D, n), stressed_req(L, stressed_pv(L, Ek, k, d, D, g))))
    return out
dT = 2.0; L = load_dT(dT); Ek = pv(dT)
SETS = {'U_A (d <= 0.90, D <= 3 h)': [(d, D, n) for d in (0.5, 0.75, 0.9) for D in (1.0, 2.0, 3.0) for n in (1, 3)],
        'U_B (d <= 1.00, D <= 4 h)': [(d, D, n) for d in (0.5, 0.75, 0.9, 1.0) for D in (1.0, 2.0, 3.0, 4.0) for n in (1, 3)]}
TESTS = [(0.9, 3.0, 1), (0.9, 3.0, 3), (1.0, 3.0, 1), (0.9, 4.0, 1), (1.0, 4.0, 3)]
RB = []
for k in (2.0, 4.0):
    allm = sorted(set(SETS['U_B (d <= 1.00, D <= 4 h)'] + TESTS))
    REQ = dict(stress_set(L, Ek, k, allm))
    Ph, Eh = size(requirement(L, k*Ek))
    Pd, Ed = size(REQ[(0.9, 3.0, 1)])
    term = float(np.interp(dT, PI.index, PI.values)) - (1 - 0.9)*k*RULE['E_b']
    Pr = max(Ph, term); Er = max(Eh, Pr*(RULE['tau0'] + RULE['tau1']*3.0)) if term > Ph else Eh
    designs = [('Historical (recorded events)', Ph, Eh), ('Dropout-aware (d = 0.90, D = 3 h)', Pd, Ed),
               ('Screening rule, Eq. (16)', Pr, Er), ('Screening rule + 16% power margin', 1.16*Pr, Er)]
    for sname, mem in SETS.items():
        sz = [size(REQ[x]) for x in mem]
        Pb = max(p for p, e in sz); Eb = max(e for p, e in sz)
        ok = all(perf(REQ[x], Pb, Eb)['months'] == 0 for x in mem)
        designs.append((f'Robust over {sname}', Pb, Eb)); print(k, sname, round(Pb), round(Eb), 'all members adequate:', ok, flush=True)
    for name, P, E in designs:
        row = dict(k=k, design=name, P_B_kW=P, E_B_kWh=E)
        for (d, D, n) in TESTS:
            p = perf(REQ[(d, D, n)], P, E); row[f'months_d{d:g}_D{D:g}_n{n}'] = p['months']; row[f'exceed_d{d:g}_D{D:g}_n{n}'] = p['max_exceed_kW']
        RB.append(row)
RBT = pd.DataFrame(RB); RBT.to_csv('tab_robust_sizing.csv', index=False); print(RBT.round(0).to_string(), flush=True)

# (B ii) margin calibration (step-27 held-out set) and independent validation (new set)
H27 = pd.DataFrame(json.load(open('results_a27.json', encoding='utf-8'))['rows'])
def design_days_alt(L, kind):
    d = pd.DataFrame({'day': day[on], 'm': mon[on], 'L': L[on]*2}).groupby(['m', 'day']).L.max().reset_index(); out = []
    for m, g in d.groupby('m'):
        g = g.sort_values('day').reset_index(drop=True)
        if kind == 'second':
            out.append([g.sort_values('L', ascending=False).day.iloc[1]] if len(g) > 1 else [g.day.iloc[0]])
        else:
            s = g.L.rolling(2).sum(); i = int(s.idxmax()); out.append(list(g.day.iloc[i - 1:i + 1]))
    return out
def rule(dT, k, d, D, Ph, Eh):
    term = float(np.interp(dT, PI.index, PI.values)) - (1 - d)*k*RULE['E_b']
    P = max(Ph, term); return P, (max(Eh, P*(RULE['tau0'] + RULE['tau1']*D)) if term > Ph else Eh)
ALPHAS = np.round(np.arange(0, 0.2501, 0.01), 2)
VAL = []; CACHE = {}
for dT in (0.25, 1.25, 2.75):
    L = load_dT(dT); Ek = pv(dT); G = {'second-highest-load working day': design_days_alt(L, 'second'), 'two consecutive working days': design_days_alt(L, 'two')}
    for k in (1.25, 2.5, 4.5):
        Ph, Eh = size(requirement(L, k*Ek))
        for d in (0.55, 0.70, 0.85, 0.97):
            for D in (1.5, 3.0):
                for gname, g in G.items():
                    rq = stressed_req(L, stressed_pv(L, Ek, k, d, D, g)); Ps, Es = size(rq); Pr, Er = rule(dT, k, d, D, Ph, Eh)
                    rec = dict(dT=dT, k=k, depth=d, dur_h=D, event=gname, P_star=Ps, E_star=Es, P_rule=Pr, E_rule=Er)
                    for a in (0.0, 0.16, 0.20, 0.25):
                        p = perf(rq, (1 + a)*Pr, Er) if Ps > 0 else dict(months=0, max_exceed_kW=0.0)
                        rec[f'months_a{int(a*100)}'] = p['months']; rec[f'exceed_a{int(a*100)}'] = p['max_exceed_kW']
                    rec['alpha_needed'] = float(max(0.0, Ps/Pr - 1)) if Pr > 0 else 0.0
                    VAL.append(rec)
    print('validation', dT, flush=True)
VT = pd.DataFrame(VAL); VT.to_csv('tab_margin_validation.csv', index=False)
need_cal = np.clip(H27.P_star/H27.P_rule - 1, 0, None)
CAL = dict(alpha_curve_calibration=[dict(alpha=float(a), adequate_share=float((need_cal <= a + 1e-9).mean())) for a in ALPHAS],
           alpha_curve_validation=[dict(alpha=float(a), adequate_share=float((VT.alpha_needed <= a + 1e-9).mean())) for a in ALPHAS],
           alpha_calibrated=float(min(a for a in ALPHAS if (need_cal <= a + 1e-9).all())),
           validation_n=int(len(VT)), validation_adequate_a0=int((VT.months_a0 == 0).sum()),
           validation_adequate_a16=int((VT.months_a16 == 0).sum()), validation_adequate_a20=int((VT.months_a20 == 0).sum()),
           validation_adequate_a25=int((VT.months_a25 == 0).sum()), validation_max_alpha_needed=float(VT.alpha_needed.max()),
           validation_max_exceed_a16_kW=float(VT.exceed_a16.max()), P_over_median_a16=float(((1.16*VT.P_rule)/VT.P_star - 1).median()*100),
           E_over_median=float((VT.E_rule/VT.E_star - 1).replace([np.inf], np.nan).median()*100))
print(json.dumps({k: v for k, v in CAL.items() if 'curve' not in k}, indent=1), flush=True)

# ---------------- (C) PV-battery trade-off and dimensionless ratios ----------------
FR = []
for dT in (1.0, 2.0, 3.0):
    L = load_dT(dT); Ek = pv(dT); g1 = design_days(L, 1)
    gross_peak = float(pd.Series(L[on]*2).groupby(mon[on]).max().mean())
    for k in (1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0):
        imp = (L - used(L, k*Ek, WL, WE)).sum()/1e6/(len(set(mon))/12); curt = (k*Ek - used(L, k*Ek, WL, WE)).sum()/(k*Ek).sum()*100
        for lev, (d, D) in (('recorded events', (0.0, 0.0)), ('d = 0.90, D = 3 h', (0.9, 3.0)), ('d = 1.00, D = 3 h', (1.0, 3.0))):
            rq = requirement(L, k*Ek) if d == 0 else stressed_req(L, stressed_pv(L, Ek, k, d, D, g1))
            P, E = size(rq); days = int((pd.Series(rq).groupby(day).max() > 0).sum()/(len(set(mon))/12))
            FR.append(dict(dT=dT, k=k, level=lev, P_B_kW=P, E_B_kWh=E, grid_import_GWh_yr=imp, curtail_pct=curt, shaving_days_yr=days,
                           gross_peak_kW=gross_peak, phi_PV=k*RATED/gross_peak, phi_flex=P/gross_peak, tau_B_h=E/P if P > 0 else 0.0))
    print('frontier', dT, flush=True)
FRT = pd.DataFrame(FR); FRT.to_csv('tab_frontier.csv', index=False)
SAT = {}
for (dT, lev), g in FRT.groupby(['dT', 'level']):
    g = g.sort_values('k').reset_index(drop=True); ks = None
    for i in range(1, len(g)):
        if g.P_B_kW[i - 1] > 0 and (g.P_B_kW[i - 1] - g.P_B_kW[i])/g.P_B_kW[i - 1]/(g.k[i] - g.k[i - 1]) < 0.02: ks = float(g.k[i - 1]); break
    SAT[f'{dT}|{lev}'] = ks
print('PV saturation points (power falls < 2% per unit k):', SAT, flush=True)

# ---------------- (D) grid charging of the reference battery (+2 degC, k = 2, recorded events) ----------------
def charge_energy(req, PB, EB):
    soc = EB; ch = 0.0; dis = 0.0; cmax = PB*DT_H
    for i in range(len(req)):
        q = req[i]
        if q > 0:
            dl = min(q, PB)*DT_H; need = min(dl/ed, soc); soc -= need; dis += need*ed
        elif not on[i]:
            add = min(cmax*ec, EB - soc); soc += add; ch += add/ec
    return ch, dis
L = load_dT(2.0); Ek = pv(2.0); yrs = len(set(mon))/12; CH = {}
for k in (2.0,):
    for lev, rq in (('recorded events', requirement(L, k*Ek)), ('d = 0.90, D = 3 h', stressed_req(L, stressed_pv(L, Ek, k, 0.9, 3.0, design_days(L, 1))))):
        P, E = size(rq); ch, dis = charge_energy(rq, P, E)
        CH[lev] = dict(P_B_kW=P, E_B_kWh=E, charge_MWh_yr=ch/1e3/yrs, discharge_MWh_yr=dis/1e3/yrs, loss_MWh_yr=(ch - dis)/1e3/yrs,
                       offpeak_cost_kTHB_yr=ch/yrs*(2.6037 + 0.3972)/1e3, onpeak_energy_avoided_kTHB_yr=dis/yrs*(4.1839 + 0.3972)/1e3)
print(json.dumps(CH, indent=1, default=float), flush=True)
json.dump(dict(monthly_feasibility_summary=SUMA.to_dict('records'), floor_threshold=AVG, robust=RB, margin=CAL, frontier=FR,
               saturation=SAT, charging=CH), open('results_a28.json', 'w'), indent=1, default=float)
print('done')

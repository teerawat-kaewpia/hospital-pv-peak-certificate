"""Step 17: held-out validation of the screening rule of step 16 (Eq. 16), on scenarios not used to fit it.

Held-out parameters lie between the fitting values: dT = 0.5, 1.5, 2.5 degC; k = 1.5, 3, 5; d = 0.6, 0.8, 0.95;
D = 1.5, 2.5, 3.5 h (81 combinations). Two event structures: (A) one dropout on the working day with the highest
on-peak load of every month, as in the fitting set; (B) dropouts on the three consecutive working days with the
highest summed load, a structure absent from the fitting set. The rule coefficients are taken unchanged from
results_a26.json; Pi(dT) is interpolated linearly between the fitted warming levels, and the historical sizes P_h, E_h
are recomputed from the recorded data at each held-out (dT, k), as a designer would.
For each scenario: exact size (P*, E*) by simulation, rule size, adequacy of the rule-sized battery (months with the cap
exceeded, largest exceedance, unserved energy), oversizing (rule / exact - 1), the largest power shortfall relative to the
exact power, (P* - P_rule)/P*, the margin on P_rule that it implies, P*/P_rule - 1, and the adequacy of the rule-sized
battery with a 16 % power margin.
Outputs: results_a27.json, tab_rule_holdout.csv."""
import json, numpy as np, pandas as pd
src = open('15_extreme_dropout_stress.py', encoding='utf-8').read().split('ROWS = []; BASE = {}')[0]
exec(src)        # setup and functions of step 15
RULE = json.load(open('results_a26.json', encoding='utf-8'))['rule']
PI = pd.Series({float(a): b for a, b in RULE['Pi'].items()}).sort_index()
EB, T0, T1 = RULE['E_b'], RULE['tau0'], RULE['tau1']
MARGIN = 0.16      # power margin on P_rule: shortfall s = 1 - P_rule/P* needs a margin of 1/(1 - s) - 1 on P_rule

def stressed_req(L, E):
    return np.where(on, np.clip((L - used(L, E, WL, WE))*2 - capv, 0, None), 0.0)
def perf(req, PB, EB_):
    u = req.copy() if (PB <= 0 or EB_ <= 0) else simulate(req, PB, EB_)
    um = pd.Series(u).groupby(mon).max()
    return dict(months=int((um > 1e-6).sum()), max_exceed_kW=float(u.max()), unserved_kWh=float(u.sum()*DT_H))
def rule(dT, k, d, D, Ph, Eh):
    term = float(np.interp(dT, PI.index, PI.values)) - (1 - d)*k*EB
    P = max(Ph, term)
    E = max(Eh, P*(T0 + T1*D)) if term > Ph else Eh
    return P, E

ROWS = []
for dT in (0.5, 1.5, 2.5):
    L = load_dT(dT); Ek = pv(dT); groups = {'A_single_day': design_days(L, 1), 'B_three_days': design_days(L, 3)}
    for k in (1.5, 3.0, 5.0):
        Ph, Eh = size(requirement(L, k*Ek))
        for d in (0.6, 0.8, 0.95):
            for D in (1.5, 2.5, 3.5):
                for sname, g in groups.items():
                    rq = stressed_req(L, stressed_pv(L, Ek, k, d, D, g))
                    Ps, Es = size(rq); Pr, Er = rule(dT, k, d, D, Ph, Eh); p = perf(rq, Pr, Er)
                    pm = perf(rq, (1 + MARGIN)*Pr, Er)
                    ROWS.append(dict(set=sname, dT=dT, k=k, depth=d, dur_h=D, P_hist=Ph, E_hist=Eh, P_star=Ps, E_star=Es,
                                     P_rule=Pr, E_rule=Er, P_under=bool(Pr < Ps - 1e-6), E_under=bool(Er < Es - 1e-6),
                                     P_over_pct=(Pr/Ps - 1)*100 if Ps > 0 else np.nan,
                                     E_over_pct=(Er/Es - 1)*100 if Es > 0 else np.nan, **{f'rule_{a}': b for a, b in p.items()},
                                     **{f'margin_{a}': b for a, b in pm.items()}))
        print(dT, k, 'done', flush=True)
T = pd.DataFrame(ROWS); T.to_csv('tab_rule_holdout.csv', index=False)

def summary(g):
    inad = g.rule_months > 0
    return dict(n=int(len(g)), adequate=int((~inad).sum()), inadequate=int(inad.sum()),
                undersizing_rate_pct=float(inad.mean()*100),
                P_under=int(g.P_under.sum()), E_under=int(g.E_under.sum()),
                months_exceeded_max=int(g.rule_months.max()), max_exceed_kW=float(g.rule_max_exceed_kW.max()),
                unserved_kWh_max=float(g.rule_unserved_kWh.max()),
                P_over_median=float(g.P_over_pct.median()), P_over_iqr=[float(g.P_over_pct.quantile(.25)), float(g.P_over_pct.quantile(.75))],
                E_over_median=float(g.E_over_pct.median()), E_over_iqr=[float(g.E_over_pct.quantile(.25)), float(g.E_over_pct.quantile(.75))],
                E_over_max=float(g.E_over_pct.max()), P_under_min_pct=float(g.P_over_pct.min()), E_under_min_pct=float(g.E_over_pct.min()),
                shortfall_max_pct_of_exact=float(((g.P_star - g.P_rule)/g.P_star).clip(lower=0).max()*100),
                margin_required_pct_of_rule=float((g.P_star/g.P_rule - 1).clip(lower=0).max()*100),
                adequate_with_margin=int((g.margin_months == 0).sum()))
OUT = {s: summary(g) for s, g in T.groupby('set')}; OUT['all'] = summary(T)
OUT['inadequate_cases'] = T[T.rule_months > 0][['set', 'dT', 'k', 'depth', 'dur_h', 'P_star', 'P_rule', 'E_star', 'E_rule', 'rule_months', 'rule_max_exceed_kW', 'rule_unserved_kWh']].to_dict('records')
print(json.dumps(OUT, indent=1, default=float))
json.dump(dict(summary=OUT, rows=ROWS), open('results_a27.json', 'w'), indent=1, default=float)

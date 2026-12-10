"""Step 19j: (A) PV-only certificate with the pair-mean correction of suspected counter misallocations, and (B) the
exact adequacy boundary for the design dropout in the power-energy map of Fig. 10a.

(A) The monthly caps and the load are rebuilt from the pair-mean corrected hospital import (as in steps 13 and 14:
    import counter only, L = E + B_corrected - X, zone shares unchanged). For the six load-model families,
    dT = 1-3 degC and theta = 0, 1, 5 %, the exact critical PV scale (reference model) and the certificate
    D_m,inf > C_m (all families) are evaluated with the corrected caps and compared with the recorded series.
(B) +2 degC, k = 2, design dropout (d = 0.90, D = 3 h, one day): the smallest battery energy E_B,min(P_B) that holds
    the cap under threshold dispatch, by bisection, at the power of the design event (largest excess) and at
    1,200-1,600 kW, each verified by dispatch simulation (adequate at E_B,min, inadequate at 0.995 E_B,min). Below the
    design power no energy suffices, because the threshold dispatch cannot deliver more than P_B.
Outputs: results_a36.json, tab_certificate_pairmean.csv, tab_adequacy_design_frontier.csv."""
import json, numpy as np, pandas as pd
src = open('19_certificate_adequacy_consensus.py', encoding='utf-8').read().split('# ---------------- (A) exact critical scale')[0]
exec(src)     # step-15 context (S, FAM, REF, L0, E0, CAP, on, mon, ...) and kappa, exact_kstar, floor_m, classify

# ---------------- (A) pair-mean corrected caps and load ----------------
def pair_mean(s):
    s = s.copy(); p1, n1, p2, n2 = s.shift(1), s.shift(-1), s.shift(2), s.shift(-2)
    a = (s > 1.2*np.fmax(p2, n1)) & (p1 < 0.8*p2); b = (s > 1.2*np.fmax(p1, n2)) & (n1 < 0.8*n2)
    v = s.values.copy(); idx = np.arange(len(s))
    for i in idx[a.values]: m_ = (v[i - 1] + v[i])/2; v[i - 1] = v[i] = m_
    for i in idx[b.values & ~a.values]:
        if i + 1 < len(v): m_ = (v[i] + v[i + 1])/2; v[i] = v[i + 1] = m_
    return pd.Series(v, index=s.index)
H = pd.read_pickle('hosp.pkl'); Lc = (H.E + pair_mean(H.B) - H.X).reindex(S.index).values
CAP_REC = CAP.copy(); CAP_COR = monthly_peaks(Lc - used(Lc, E0, WL, WE))

def model_load(mdl, base, dT):
    X = S.copy(); X[TFE] = X[TFE] + dT
    return np.clip(base + mdl.predict(X) - mdl.predict(S), 0, None)

MODELS = {name: (REF if 'reference' in name else f(TN0).fit(M)) for name, f in FAM.items()}
ROWS = []
for case, base, caps in (('recorded', L0, CAP_REC), ('pair-mean', Lc, CAP_COR)):
    CAP = caps                                                       # exact_kstar and floor_m read the global CAP
    for name, mdl in MODELS.items():
        for dT in (1.0, 2.0, 3.0):
            L = model_load(mdl, base, dT); Ek = pv(dT)
            for th in (0.0, 0.01, 0.05):
                keep = (E0[:, None]*WE) > th*ZKWP*DT_H + 1e-9; fl = floor_m(L, keep)
                ks = exact_kstar(L, Ek, keep) if 'reference' in name else {}
                for m in caps.index:
                    ROWS.append(dict(case=case, model=name, dT=dT, theta=th, month=m, cap_kW=float(caps[m]), floor_kW=float(fl[m]),
                                     infeasible=bool(fl[m] > caps[m] + 1e-6), k_exact=ks.get(m, np.nan),
                                     status=classify(ks[m], fl[m], caps[m]) if ks else ''))
        print(case, name, flush=True)
CAP = CAP_REC
T = pd.DataFrame(ROWS); T.to_csv('tab_certificate_pairmean.csv', index=False)
SUM = []
for (case, dT, th), g in T.groupby(['case', 'dT', 'theta']):
    r = g[g.model.str.contains('reference')]; n = g.groupby('month').infeasible.sum(); ref_inf = set(r[r.infeasible].month)
    SUM.append(dict(case=case, dT=dT, theta=th, **{s: int((r.status == s).sum()) for s in ('PV-feasible', 'PV-limited', 'PV-infeasible')},
                    reference_infeasible=len(ref_inf), reference_infeasible_all_six=int(n[list(ref_inf)].eq(6).sum()) if ref_inf else 0,
                    any_family=int((n > 0).sum()), months_reference_infeasible=sorted(ref_inf)))
SUMT = pd.DataFrame(SUM); print(SUMT.drop(columns='months_reference_infeasible').to_string(), flush=True)
CHG = {m: dict(cap_recorded=float(CAP_REC[m]), cap_pair_mean=float(CAP_COR[m])) for m in CAP_REC.index if abs(CAP_REC[m] - CAP_COR[m]) > 1e-6}
print('months whose cap changes:', CHG, flush=True)

# ---------------- (B) exact adequacy boundary for the design event (Fig. 10a) ----------------
dT, k = 2.0, 2.0; L = load_dT(dT); Ek = pv(dT)
design = np.where(on, np.clip((L - used(L, stressed_pv(L, Ek, k, 0.9, 3.0, design_days(L, 1)), WL, WE))*2 - capv, 0, None), 0.0)
PD = float(design.max()); FR = []
for P in (PD, 1200.0, 1300.0, 1400.0, 1500.0, 1600.0):
    lo, hi = 0.0, 20000.0
    for _ in range(30):
        mid = (lo + hi)/2; lo, hi = (lo, mid) if simulate(design, P, mid).max() <= 1e-6 else (mid, hi)
    ok_at = simulate(design, P, hi).max() <= 1e-6; fail_below = simulate(design, P, 0.995*hi).max() > 1e-6
    FR.append(dict(P_B_kW=P, E_B_min_kWh=hi, adequate_at_Emin=bool(ok_at), inadequate_at_0995Emin=bool(fail_below)))
    print('design E_min', round(P, 1), round(hi, 1), ok_at, fail_below, flush=True)
below = bool(simulate(design, PD - 1.0, 20000.0).max() > 1e-6)
pd.DataFrame(FR).to_csv('tab_adequacy_design_frontier.csv', index=False)
json.dump(dict(summary=SUM, cap_changes=CHG, design_power_kW=PD, design_frontier=FR, inadequate_just_below_design_power_at_20MWh=below),
          open('results_a36.json', 'w'), indent=1, default=float)
print('done')

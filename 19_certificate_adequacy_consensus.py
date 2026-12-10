"""Step 19: exact PV-only feasibility certificate, power-energy adequacy map and model consensus
(zone-level balance, monthly cap on the 30-min on-peak proxy).

(A) Exact critical PV scale. For an on-peak interval t, the net import as a function of the PV scale k,
        G_t(k) = sum_z max(0, L_zt - k E_zt),
    is continuous, non-increasing and piecewise linear with breakpoints b_z = L_zt / E_zt. The smallest kappa_t with
    G_t(kappa_t) <= C_m is found exactly on the linear segment that contains it; kappa_t is infinite if and only if
    sum_{z: E_zt = 0} L_zt > C_m. Because D_m(k) = max_t G_t(k) <= C_m holds iff every interval satisfies it,
        k_m* = max(1, max_{t in on(m)} kappa_t),
    and month m is PV-infeasible iff D_m,inf > C_m (the certificate). If D_m,inf = C_m, k_m* is finite (the largest
    breakpoint of the binding intervals). The exact k_m* is compared with the grid search of step 18 (step 0.05) for the
    reference model, dT = 0-3 degC and theta = 0, 1, 5 %; theta refers to the present-fleet output of each zone relative
    to its present rating (equivalently, scaled output relative to scaled rating), as in step 18.
(B) Model consensus: D_m,inf for the six load-model families (dT = 1-3 degC, theta = 0, 1, 5 %); A_m = share of
    families for which month m is PV-infeasible (certificate D_m,inf > C_m).
(C) Power-energy adequacy map at +2 degC, k = 2: months with the cap exceeded under the design dropout (d = 0.90,
    D = 3 h, one day) and number of U_B members (32) with any exceedance, over a grid of battery power and energy;
    minimum energy E_B,min(P_B) over U_B (bisection to 20 MWh) at P_B = P_UB (the largest excess of the gross load over
    the cap among the members of U_B), 1,500, 1,600 and 2,000 kW, each verified by full dispatch simulation (adequate at
    E_B,min, inadequate at 0.995 E_B,min); batteries just below P_UB are checked at 20 MWh.
Outputs: results_a29.json, tab_exact_kcrit.csv, tab_model_consensus.csv, tab_adequacy_PE.csv."""
import json, time, numpy as np, pandas as pd
src = open('15_extreme_dropout_stress.py', encoding='utf-8').read().split('ROWS = []; BASE = {}')[0]
exec(src)     # S, M, FAM, TN0, TFE, WL, WE, used, on, mon, day, hr, capv, CAP, REF, F0, load_dT, pv, design_days, stressed_pv, simulate, size
ZKWP = np.array([2256.24, 207.06, 49.98]); KS6 = np.round(np.arange(1.0, 6.0001, 0.05), 2); TOL = 1e-9

CERT_TOL = 1e-6    # kW; one tolerance for the certificate here and in steps 19i (F0 > C + CERT_TOL means PV-infeasible)

def kappa(Lz, Ez, C, tol=CERT_TOL):
    """Smallest kappa >= 0 with sum_z max(0, Lz - kappa Ez) <= C (kW); inf if impossible.
    Inputs must be finite, loads non-negative; zones with Ez <= 0 produce nothing at any scale.
    If C < F0 <= C + tol (no-PV load above the cap only within the tolerance), the interval counts as feasible and the
    returned scale is the largest breakpoint, where only the no-PV load remains (0 if no zone produces)."""
    Lz = np.asarray(Lz, dtype=float); Ez = np.asarray(Ez, dtype=float)
    if not (np.isfinite(Lz).all() and np.isfinite(Ez).all() and np.isfinite(C)):
        raise ValueError('kappa: non-finite load, PV or cap')
    if (Lz < 0).any(): raise ValueError('kappa: negative load')
    F0 = float(sum(l for l, e in zip(Lz, Ez) if e <= 0))
    if F0 > C + tol: return np.inf
    if float(sum(Lz)) <= C + 1e-9: return 0.0
    act = sorted([(l/e, l, e) for l, e in zip(Lz, Ez) if e > 0])     # breakpoints ascending
    if not act: return 0.0                                             # no PV, total load within C + tol
    lo = 0.0
    for j, (b, _, _) in enumerate(act):
        A = F0 + sum(l for _, l, _ in act[j:]); B = sum(e for _, _, e in act[j:])
        k = (A - C)/B                                                  # linear on [lo, b] with active zones act[j:]
        if k <= b + 1e-12: return max(lo, k)
        lo = b
    return act[-1][0]                                                  # reached only when C < F0 <= C + tol (or F0 == C)

def exact_kstar(L, Ek, keep):
    Lz = L[:, None]*WL*2; Ez = Ek[:, None]*WE*2*keep                  # kW
    out = {}
    for m in CAP.index:
        idx = np.where(on & (mon == m))[0]; C = float(CAP[m]); kmax = 0.0
        for i in idx:
            kv = kappa(Lz[i], Ez[i], C)
            if kv > kmax: kmax = kv
            if kmax == np.inf: break
        out[m] = max(1.0, kmax)
    return out

def floor_m(L, keep):
    Ginf = (L[:, None]*WL*(~keep)).sum(axis=1); return pd.Series(Ginf[on]*2).groupby(mon[on]).max()

def grid_kstar(L, Ek, keep):
    Lz = L[:, None]*WL; Ezk = Ek[:, None]*WE*keep; res = {}
    peaks = {k: pd.Series(np.clip(Lz - k*Ezk, 0, None).sum(axis=1)[on]*2).groupby(mon[on]).max() for k in KS6}
    for m in CAP.index: res[m] = next((k for k in KS6 if peaks[k][m] <= CAP[m] + 1e-6), np.nan)
    return res

def classify(ks, floor, cap):
    if ks <= 6.0 + 1e-9: return 'PV-feasible'
    return 'PV-limited' if ks < np.inf else 'PV-infeasible'

def load_model(m, dT):
    if dT == 0: return L0.copy()
    X = S.copy(); X[TFE] = X[TFE] + dT
    return np.clip(L0 + m.predict(X) - m.predict(S), 0, None)

# ---------------- (A) exact critical scale vs grid search (reference model) ----------------
EX = []; TIM = dict(exact_s=0.0, grid_s=0.0)
for dT in (0.0, 1.0, 2.0, 3.0):
    L = load_dT(dT); Ek = pv(dT)
    for th in (0.0, 0.01, 0.05):
        keep = (E0[:, None]*WE) > th*ZKWP*DT_H + 1e-9
        t0 = time.time(); ex = exact_kstar(L, Ek, keep); TIM['exact_s'] += time.time() - t0
        t0 = time.time(); gr = grid_kstar(L, Ek, keep); TIM['grid_s'] += time.time() - t0
        fl = floor_m(L, keep)
        for m in CAP.index:
            EX.append(dict(dT=dT, theta=th, month=m, cap_kW=float(CAP[m]), floor_kW=float(fl[m]), k_exact=ex[m], k_grid=gr[m],
                           status=classify(ex[m], fl[m], CAP[m]), certificate=bool(fl[m] > CAP[m] + CERT_TOL)))
    print('exact', dT, flush=True)
EXT = pd.DataFrame(EX); EXT.to_csv('tab_exact_kcrit.csv', index=False)
fin = EXT[(EXT.k_exact <= 6) & EXT.k_grid.notna()]
CHECK = dict(n=int(len(EXT)), grid_minus_exact_max=float((fin.k_grid - fin.k_exact).max()), grid_minus_exact_min=float((fin.k_grid - fin.k_exact).min()),
             grid_ceiling_ok=bool(((fin.k_grid - fin.k_exact) >= -1e-9).all() and ((fin.k_grid - fin.k_exact) < 0.05 + 1e-9).all()),
             class_agreement=int((((EXT.k_exact <= 6) == EXT.k_grid.notna())).sum()),
             certificate_equals_infinite=bool((EXT.certificate == (EXT.k_exact == np.inf)).all()),
             boundary_months=EXT[(abs(EXT.floor_kW - EXT.cap_kW) <= 0.5)][['dT', 'theta', 'month', 'k_exact', 'status']].to_dict('records'))
SUMX = EXT.groupby(['dT', 'theta']).status.value_counts().unstack(fill_value=0).reset_index()
print(json.dumps({k: v for k, v in CHECK.items()}, indent=1, default=float), '\n', SUMX.to_string(), flush=True)
print('run time (machine-dependent, not stored in results_a29.json):', {k: round(v, 2) for k, v in TIM.items()}, flush=True)

# ---------------- (B) model consensus ----------------
CON = []
for name, f in FAM.items():
    mdl = REF if 'reference' in name else f(TN0).fit(M)
    for dT in (1.0, 2.0, 3.0):
        L = load_model(mdl, dT); Ek = pv(dT)
        for th in (0.0, 0.01, 0.05):
            keep = (E0[:, None]*WE) > th*ZKWP*DT_H + 1e-9; fl = floor_m(L, keep)
            for m in CAP.index:
                CON.append(dict(model=name, dT=dT, theta=th, month=m, floor_kW=float(fl[m]), cap_kW=float(CAP[m]), infeasible=bool(fl[m] > CAP[m] + 1e-6)))
    print('consensus', name, flush=True)
CT = pd.DataFrame(CON); CT.to_csv('tab_model_consensus.csv', index=False)
AGG = CT.groupby(['dT', 'theta', 'month']).infeasible.mean().rename('A_m').reset_index()
CONS = []
for (dT, th), g in AGG.groupby(['dT', 'theta']):
    ref_inf = set(CT[(CT.model.str.contains('reference')) & (CT.dT == dT) & (CT.theta == th) & CT.infeasible].month)
    CONS.append(dict(dT=dT, theta=th, reference_infeasible=len(ref_inf),
                     unanimous=int((g.A_m == 1).sum()), majority=int((g.A_m > 0.5).sum()), any_family=int((g.A_m > 0).sum()),
                     reference_infeasible_unanimous=int(g[g.month.isin(ref_inf)].A_m.eq(1).sum()),
                     reference_infeasible_A_min=float(g[g.month.isin(ref_inf)].A_m.min()) if ref_inf else np.nan))
print(pd.DataFrame(CONS).to_string(), flush=True)

# ---------------- (C) power-energy adequacy map (+2 degC, k = 2) ----------------
dT, k = 2.0, 2.0; L = load_dT(dT); Ek = pv(dT)
def sreq(E): return np.where(on, np.clip((L - used(L, E, WL, WE))*2 - capv, 0, None), 0.0)
design = sreq(stressed_pv(L, Ek, k, 0.9, 3.0, design_days(L, 1)))
UB = [sreq(stressed_pv(L, Ek, k, d, D, design_days(L, n))) for d in (0.5, 0.75, 0.9, 1.0) for D in (1.0, 2.0, 3.0, 4.0) for n in (1, 3)]
def months_exceeded(req, P, E):
    u = simulate(req, P, E); return int((pd.Series(u).groupby(mon).max() > 1e-6).sum())
PG = [300, 400, 500, 600, 700, 800, 900, 1000, 1100, 1200, 1300, 1400, 1500, 1600]
EG = [500, 1000, 1500, 2000, 2500, 3000, 3500, 4000, 4500, 5000, 5500, 6000, 6500, 7000]
AD = []
for P in PG:
    for E in EG:
        fails = [months_exceeded(r, P, E) for r in UB]
        AD.append(dict(P_B_kW=P, E_B_kWh=E, design_months=months_exceeded(design, P, E), UB_members_failing=int(sum(f > 0 for f in fails)), UB_max_months=int(max(fails))))
    print('adequacy P', P, flush=True)
ADT = pd.DataFrame(AD); ADT.to_csv('tab_adequacy_PE.csv', index=False)
PUB = max(float(r.max()) for r in UB); EMIN = []
for P in (PUB, 1500.0, 1600.0, 2000.0):
    lo, hi = 0.0, 20000.0
    for _ in range(30):
        mid = (lo + hi)/2; ok = all(simulate(r, P, mid).max() <= 1e-6 for r in UB); lo, hi = (lo, mid) if ok else (mid, hi)
    # verification by full dispatch simulation: E_min holds the cap under every member, 0.5 % less energy does not
    ok_at = all(simulate(r, P, hi).max() <= 1e-6 for r in UB); fail_below = not all(simulate(r, P, 0.995*hi).max() <= 1e-6 for r in UB)
    EMIN.append(dict(P_B_kW=P, E_B_min_kWh=hi, adequate_at_Emin=bool(ok_at), inadequate_at_0995Emin=bool(fail_below)))
    print('E_min', round(P), round(hi), ok_at, fail_below, flush=True)
P_BELOW = [dict(P_B_kW=P, adequate_at_20MWh=bool(all(simulate(r, P, 20000.0).max() <= 1e-6 for r in UB))) for P in (PUB - 1.0, 0.99*PUB)]
print('power just below P_UB at 20 MWh:', P_BELOW, flush=True)
json.dump(dict(check=CHECK, summary_exact=SUMX.to_dict('records'), consensus=CONS, adequacy=AD, P_UB_max_excess=PUB, E_min=EMIN, power_below_P_UB=P_BELOW),
          open('results_a29.json', 'w'), indent=1, default=float)
print('done')

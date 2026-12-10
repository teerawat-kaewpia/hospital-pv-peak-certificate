"""Step 19e: orientation versus availability of PV (+2 degC, zone-level balance, monthly cap on the 30-min proxy).

The existing 2,513.28 kWp keeps its measured profile, interruptions included. New capacity (K - 1 times the existing
fleet, in the zone shares of the existing fleet) is added in
  orientation: 'present' (the effective orientation of the existing fleet) or 'reallocated' (best mix of the roof + west
               set of step 19d: present, east/south/west 10 deg, west 30 deg, west facade),
  availability: 'shared' (new arrays share the daylight interruptions of the existing fleet, ratio profiles of step 19d)
               or 'independent' (new arrays produce in the zone interruptions of the existing fleet, outage-filled
               profiles of step 19d).
A fifth case restores the existing fleet as well (existing outage-filled, new present orientation, independent).
(1) 2 x 2 (+ restored) at K = 2 and 4: smallest largest excess over the caps (LP over all 42 months; one new mix).
(2) Monthly evidence for every month that is PV-infeasible under any of the six load-model families (reference model
    unless stated): binding interval, sun elevation, excess over the cap at K = 2 in the four cases, certificate status
    in each case for the six families, and smallest total capacity that holds the cap (reference model).
(3) Battery at K = 2 for the five cases: recorded events, partial dropout (d = 0.90, D = 3 h) and complete dropout
    (d = 1.00, D = 3 h) on the highest-load working day, and robust sizing over U_B (32 members) with the members that
    set the power and the energy.
Outputs: results_a32.json, tab_availability_2x2.csv, tab_availability_monthly.csv (Fig. S4 is drawn in step 25)."""
import json, numpy as np, pandas as pd
from scipy.optimize import linprog
from scipy.sparse import coo_matrix, vstack, hstack, identity, csr_matrix
src = open('19d_orientation_reallocation.py', encoding='utf-8').read().split('# ---------------- (i) orientation-independent certificate')[0]
exec(src)     # 19d set-up: PROF, RAW, ORI, SETS, ZOUT, ELEV, Lz, req_z, ... and step-15 objects (FAM, M, S, TN0, TFE, L0, size, design_days ...)
OUT = {}
NEWSET = {'present': ['present'], 'reallocated': SETS['roof + west']}
AVAIL = {'shared': 'ratio', 'independent': 'outage-filled'}
EXIST = {'measured': PROF['ratio']['present'], 'restored': PROF['outage-filled']['present']}
EXIST_RAW = {'measured': RAW['ratio']['present'], 'restored': RAW['outage-filled']['present']}
CASES = [('present', 'shared', 'measured'), ('reallocated', 'shared', 'measured'), ('present', 'independent', 'measured'),
         ('reallocated', 'independent', 'measured'), ('present', 'independent', 'restored')]
cname = lambda c: f'{c[0]} orientation, {c[1]} availability' + (', existing restored' if c[2] == 'restored' else '')

def lp_fixed(Lzk, case, K):
    """One mix of new capacity (sum = K - 1) minimising the largest excess over the caps; returns (excess kW, mix)."""
    ori, av, ex = case; os_ = NEWSET[ori]; idx = np.where(on)[0]; n = len(idx); no = len(os_)
    A1 = []; rhs = []
    for z in range(3):
        Ez = np.stack([PROF[AVAIL[av]][o][idx, z] for o in os_], axis=1)*2
        A1.append(hstack([csr_matrix(-Ez), coo_matrix((-np.ones(n), (np.arange(n), z*n + np.arange(n))), shape=(n, 3*n)), csr_matrix((n, 1))]))
        rhs.append(-(Lzk[idx, z] - EXIST[ex][idx, z]*2))
    A2 = hstack([csr_matrix((n, no)), hstack([identity(n)]*3), csr_matrix(-np.ones((n, 1)))])
    A = vstack(A1 + [A2]).tocsr(); b = np.concatenate(rhs + [capv[idx]])
    Aeq = csr_matrix(np.concatenate([np.ones(no), np.zeros(3*n + 1)])[None, :])
    c = np.zeros(no + 3*n + 1); c[-1] = 1.0
    res = linprog(c, A_ub=A, b_ub=b, A_eq=Aeq, b_eq=[K - 1.0], bounds=[(0, None)]*(no + 3*n + 1), method='highs')
    assert res.status == 0, res.message
    return max(float(res.x[-1]), 0.0), dict(zip(os_, map(float, res.x[:no])))
def lp_mincap(Lzk, case, m):
    """Smallest new capacity that holds the cap of month m (existing fleet kept); total k = 1 + new; inf if impossible."""
    ori, av, ex = case; os_ = NEWSET[ori]; idx = np.where(on & (mon == m))[0]; n = len(idx); no = len(os_)
    A1 = []; rhs = []
    for z in range(3):
        Ez = np.stack([PROF[AVAIL[av]][o][idx, z] for o in os_], axis=1)*2
        A1.append(hstack([csr_matrix(-Ez), coo_matrix((-np.ones(n), (np.arange(n), z*n + np.arange(n))), shape=(n, 3*n))]))
        rhs.append(-(Lzk[idx, z] - EXIST[ex][idx, z]*2))
    A2 = hstack([csr_matrix((n, no)), hstack([identity(n)]*3)])
    A = vstack(A1 + [A2]).tocsr(); b = np.concatenate(rhs + [np.full(n, CAP[m])])
    res = linprog(np.concatenate([np.ones(no), np.zeros(3*n)]), A_ub=A, b_ub=b, bounds=[(0, None)]*(no + 3*n), method='highs')
    # 0 = optimal, 2 = proven infeasible; any other status is a solver failure, not PV-infeasibility
    if res.status not in (0, 2): raise RuntimeError(f'LP for month {m} ({case}): status {res.status}, {res.message}')
    return 1.0 + float(res.x[:no].sum()) if res.status == 0 else np.inf
def zone_series(case, mix):
    ori, av, ex = case
    return EXIST[ex] + sum(v*PROF[AVAIL[av]][o] for o, v in mix.items())
def floor_case(Lzk, case):
    """Certificate floor: load of the zones in which neither the existing fleet nor any new orientation produces."""
    ori, av, ex = case
    absent = EXIST_RAW[ex] <= 1e-12
    for o in NEWSET[ori]: absent &= RAW[AVAIL[av]][o] <= 1e-12
    return (Lzk*absent).sum(axis=1)

# ---------------- (1) 2 x 2 at K = 2 and 4 ----------------
TAB = []; MIX = {}
for K in (2.0, 4.0):
    for case in CASES:
        s, mix = lp_fixed(Lz, case, K); MIX[(K, case)] = mix
        Ez = zone_series(case, mix); P = float(req_z(Ez).max())
        fl = pd.Series(floor_case(Lz, case)[on]).groupby(mon[on]).max()
        TAB.append(dict(K=K, orientation=case[0], availability=case[1], existing=case[2], P_LP_kW=s, P_check_kW=P,
                        infeasible_months=int(sum(fl[m] > CAP[m] + 1e-6 for m in MONTHS)), mix={o: round(v, 3) for o, v in mix.items()}))
        print('(1)', K, cname(case), round(s, 1), round(P, 1), TAB[-1]['infeasible_months'], TAB[-1]['mix'], flush=True)
TT = pd.DataFrame(TAB); TT.to_csv('tab_availability_2x2.csv', index=False)
def eff(K, a, b):
    g = lambda o, av, ex='measured': TT[(TT.K == K) & (TT.orientation == o) & (TT.availability == av) & (TT.existing == ex)].P_LP_kW.iloc[0]
    return g(*a) - g(*b)
OUT['2x2'] = dict(rows=TAB, effects={str(K): dict(orientation_shared=float(eff(K, ('present', 'shared'), ('reallocated', 'shared'))),
                                                   orientation_independent=float(eff(K, ('present', 'independent'), ('reallocated', 'independent'))),
                                                   availability_present=float(eff(K, ('present', 'shared'), ('present', 'independent'))),
                                                   availability_reallocated=float(eff(K, ('reallocated', 'shared'), ('reallocated', 'independent'))),
                                                   restoring_existing=float(eff(K, ('present', 'independent'), ('present', 'independent', 'restored'))))
                                     for K in (2.0, 4.0)})
print(json.dumps(OUT['2x2']['effects'], indent=1), flush=True)

# ---------------- (2) monthly evidence with the six load-model families ----------------
def load_model(mdl, dT):
    X = S.copy(); X[TFE] = X[TFE] + dT
    return np.clip(L0 + mdl.predict(X) - mdl.predict(S), 0, None)
FAML = {}
for name, f in FAM.items():
    FAML[name] = L if 'reference' in name else load_model(f(TN0).fit(M), dT)
    print('family load', name, flush=True)
INF = {}
for name, Lf in FAML.items():
    Lzf = Lf[:, None]*WL*2
    for case in CASES[:4]:
        fl = pd.Series(floor_case(Lzf, case)[on]).groupby(mon[on]).max()
        INF[(name, case)] = {m: bool(fl[m] > CAP[m] + 1e-6) for m in MONTHS}
UNION = sorted({m for (name, case), d in INF.items() if case == CASES[0] for m, v in d.items() if v})
G0 = floor_case(Lz, CASES[0]); MROW = []
for m in UNION:
    idx = np.where(on & (mon == m))[0]; i = idx[np.argmax(G0[idx])]
    row = dict(month=m, binding_time=str(S.index[i]), sun_elevation=float(ELEV[i]), after_sunset=bool(ELEV[i] <= 0),
               existing_zone_outage=bool(ZOUT[i].any()), floor_excess_kW=float(G0[i] - CAP[m]))
    for case in CASES[:4]:
        Ez = zone_series(case, MIX[(2.0, case)]); rq = req_z(Ez)
        row[f'excess_K2_{case[0]}_{case[1]}_kW'] = float(rq[mon == m].max())
        row[f'families_infeasible_{case[0]}_{case[1]}'] = int(sum(INF[(name, case)][m] for name in FAM))
        row[f'k_ref_{case[0]}_{case[1]}'] = lp_mincap(Lz, case, m)
    MROW.append(row)
MT = pd.DataFrame(MROW); MT.to_csv('tab_availability_monthly.csv', index=False)
ref_inf = [m for m in MONTHS if INF[('GBM, monotone (reference)', CASES[0])][m]]
unan = [m for m in MONTHS if all(INF[(n, CASES[0])][m] for n in FAM)]
best = CASES[3]
OUT['monthly'] = dict(rows=MROW, union_months=len(UNION), reference_infeasible=ref_inf, unanimous=unan,
                      unanimous_after_sunset=int(MT[MT.month.isin(unan)].after_sunset.sum()),
                      reference_after_sunset=int(MT[MT.month.isin(ref_inf)].after_sunset.sum()),
                      best_case_infeasible_reference=[m for m in MONTHS if INF[('GBM, monotone (reference)', best)][m]],
                      best_case_infeasible_all_six=[m for m in MONTHS if all(INF[(n, best)][m] for n in FAM)],
                      best_case_infeasible_any=[m for m in MONTHS if any(INF[(n, best)][m] for n in FAM)])
print(MT.round(1).to_string(), '\n', json.dumps({k: v for k, v in OUT['monthly'].items() if k != 'rows'}, indent=1, default=float), flush=True)

# ---------------- (3) battery at K = 2 ----------------
def stressed_z(Ez, depth, dur, groups):
    """Design dropout on zone PV (n x 3), worst start per day as in step 15 (same as step 19d)."""
    E = Ez.copy()
    for g in groups:
        for d in g:
            ii = IDX[d]; bestv, bs = -1.0, None
            for s in STARTS:
                win = (hr[ii] >= s) & (hr[ii] < s + dur); e = E[ii].copy(); e[win] *= (1 - depth)
                Lzi = L[ii][:, None]*WL[ii]; G = (Lzi - np.minimum(Lzi, e)).sum(axis=1)
                ex = np.clip(G*2 - capv[ii], 0, None)*on[ii]; score = ex.max() + 1e-3*ex.sum()
                if score > bestv: bestv, bs = score, win
            E[ii[bs]] *= (1 - depth)
    return E
UBM = [(d, D, n) for d in (0.5, 0.75, 0.9, 1.0) for D in (1.0, 2.0, 3.0, 4.0) for n in (1, 3)]
DD = {n: design_days(L, n) for n in (1, 3)}
BAT = []
for case in CASES:
    Ez = zone_series(case, MIX[(2.0, case)])
    rec = size(req_z(Ez)); part = size(req_z(stressed_z(Ez, 0.9, 3.0, DD[1]))); comp = size(req_z(stressed_z(Ez, 1.0, 3.0, DD[1])))
    sz = {u: size(req_z(stressed_z(Ez, u[0], u[1], DD[u[2]]))) for u in UBM}
    uP = max(sz, key=lambda u: sz[u][0]); uE = max(sz, key=lambda u: sz[u][1])
    BAT.append(dict(case=cname(case), recorded=rec, partial_d09_3h=part, complete_d10_3h=comp, UB=(sz[uP][0], sz[uE][1]),
                    UB_power_member=dict(depth=uP[0], dur_h=uP[1], days=uP[2]), UB_energy_member=dict(depth=uE[0], dur_h=uE[1], days=uE[2])))
    print('(3)', BAT[-1], flush=True)
OUT['battery_K2'] = BAT

json.dump(OUT, open('results_a32.json', 'w'), indent=1, default=float)
print('done')

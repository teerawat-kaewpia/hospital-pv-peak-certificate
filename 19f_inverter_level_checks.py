"""Step 19f: inverter-level checks of the orientation and availability assumptions of steps 19d-19e.

Input: data/inverter_level_portal_export.csv (portal export of the 20 string inverters: zone, datetime, inverter_name,
equipment_status, actual_daily_production_kwh; 30-min, interval end). Zone-1 portal names were re-assigned to other
machines on 13 June 2023 14:30; earlier rows are relabelled so that each name follows its machine.
(1) Orientation: the effective orientation (tilt 0-40 deg, azimuth 45-315 deg) of each inverter is fitted to its output
    from 14 June 2023 to 13 June 2024 (training), with the Erbs/Hay-Davies plane-of-array irradiance of the measured GHI
    as in step 19d. On the held-out period (14 June 2024 to the end), each inverter's output is predicted from the
    measured fleet output as share x fleet x POA_unit / POA_fleet (the irradiance-ratio method of step 19d) and, as a
    benchmark, as share x fleet (common fleet profile). Compared: the share of output in intervals ending 16:00-18:30 and
    the bias of the predicted output in those intervals.
(2) Availability: for the daylight intervals that bind the PV-infeasible interruption months (step 19d), the output and
    status of every inverter, the zone import and the length of the contiguous stop.
Outputs: results_a33.json, tab_inverter_orientation.csv, tab_inverter_interruptions.csv."""
import json, numpy as np, pandas as pd, pvlib
SRC = 'data/inverter_level_portal_export.csv'
SWITCH = pd.Timestamp('2023-06-13 14:30')
MAP = {'09': '17', '16': '16', '02': '02', '12': '15', '15': '13', '01': '07', '10': '01', '14': '11', '17': '14', '03': '09', '05': '12',
       '08': '06', '06': '04', '07': '10', '04': '05', '13': '08', '11': '03'}
d = pd.read_csv(SRC, usecols=['zone', 'datetime', 'inverter_name', 'equipment_status', 'actual_daily_production_kwh'])
d['t'] = pd.to_datetime(d.datetime); d['z'] = d.zone.str[-1]; d['n'] = d.inverter_name.str.extract(r'INVERTER (\d\d)')[0]
k = (d.z == '1') & (d.t < SWITCH); d.loc[k, 'n'] = d.loc[k, 'n'].map(MAP)
d['unit'] = 'Z' + d.z + '-' + d.n
d = d.drop_duplicates(['unit', 't']).sort_values(['unit', 't']); d['date'] = d.t.dt.normalize()
g = d.groupby(['unit', 'date']); dt = g['t'].diff().dt.total_seconds()/60
d['e'] = g['actual_daily_production_kwh'].diff(); d.loc[(dt != 30) | (d.e < 0) | (d.e > 60), 'e'] = np.nan
P = d.pivot(index='t', columns='unit', values='e').asfreq('30min'); P.loc['2023-06-12 15:00':'2023-06-13 15:00'] = np.nan
ST = d.assign(b=d.equipment_status != 'ปกติ').pivot(index='t', columns='unit', values='b').reindex(P.index)
H = pd.read_pickle('hosp.pkl'); H = H[~H.index.duplicated()]
idx = P.index.intersection(H.index); P, ST, H = P.loc[idx], ST.loc[idx], H.loc[idx]
OUT = dict(units=list(P.columns), inverter_sum_over_zone_counters=float(P.sum(axis=1, min_count=20).sum()/H.E[P.notna().all(axis=1)].sum()))

# ---------------- (1) orientation ----------------
t = (idx - pd.Timedelta(minutes=15)).tz_localize('Asia/Bangkok')
loc = pvlib.location.Location(19.91, 99.83, 'Asia/Bangkok', 390)
sp = loc.get_solarposition(t); cs = loc.get_clearsky(t, model='ineichen'); ghi = np.clip(H.G.fillna(0).values, 0, None)
erbs = pvlib.irradiance.erbs(ghi, sp.zenith.values, t); dni_x = pvlib.irradiance.get_extra_radiation(t).values
def poa(tilt, az, g=ghi, dni=erbs['dni'], dhi=erbs['dhi']):
    r = pvlib.irradiance.get_total_irradiance(tilt, az, sp.apparent_zenith.values, sp.azimuth.values, np.asarray(dni), g, np.asarray(dhi), dni_extra=dni_x, model='haydavies')
    return np.nan_to_num(np.asarray(r['poa_global']), nan=0.0)
def poa_cs(tilt, az): return poa(tilt, az, cs.ghi.values, cs.dni.values, cs.dhi.values)
GRID = [(0, 90)] + [(tl, az) for tl in (5, 10, 15, 20, 30, 40) for az in range(45, 316, 15)]
POA = {o: poa(*o) for o in GRID}
hr = (idx.hour + idx.minute/60).values
TRAIN = (idx >= '2023-06-14') & (idx < '2024-06-14'); TEST = idx >= '2024-06-14'
fleet = H.E.values; day = ghi > 50
def fit(y, mask):
    best = None
    for o, p in POA.items():
        m = mask & np.isfinite(y); c = (y[m]*p[m]).sum()/(p[m]**2).sum(); r2 = 1 - ((y[m] - c*p[m])**2).sum()/((y[m] - y[m].mean())**2).sum()
        if best is None or r2 > best[1]: best = (o, r2)
    return best
OF, R2F = fit(fleet, TRAIN & day & (fleet > 0)); OUT['fleet_fit_train'] = dict(tilt=OF[0], azimuth=OF[1], R2=R2F)
late = (hr > 15.5) & (hr <= 18.5)
rows = []
for u in P.columns:
    y = P[u].values; ok = np.isfinite(y)
    o, r2 = fit(y, TRAIN & day & (y > 0) & ok)
    share = np.nansum(y[TRAIN & ok])/np.nansum(fleet[TRAIN & ok])
    Pu, Pr, Pucs, Prcs = POA[o], POA[OF], poa_cs(*o), poa_cs(*OF)
    r = np.where(Pr >= 20, Pu/np.maximum(Pr, 1e-9), np.where(Prcs > 1, Pucs/np.maximum(Prcs, 1e-9), 0.0))
    pr, pn = share*fleet*np.clip(r, 0, 10), share*fleet
    m = TEST & ok & np.isfinite(fleet) & (fleet > 0) & (y > 0); lm = m & late
    rows.append(dict(unit=u, tilt=o[0], azimuth=o[1], fit_R2_train=r2, late_share_measured=y[lm].sum()/y[m].sum(),
                     late_share_ratio=pr[lm].sum()/pr[m].sum(), late_share_fleet=pn[lm].sum()/pn[m].sum(),
                     late_bias_ratio_pct=(pr[lm].sum()/y[lm].sum() - 1)*100, late_bias_fleet_pct=(pn[lm].sum()/y[lm].sum() - 1)*100,
                     west_leaning=bool(o[1] > 180), az_lim=bool(o[1] in (45, 315))))
R = pd.DataFrame(rows); R.to_csv('tab_inverter_orientation.csv', index=False)
W = R[R.west_leaning]
OUT['orientation'] = dict(rows=rows, tilt_range=[float(R.tilt.min()), float(R.tilt.max())], n_west=int(len(W)),
                          late_share_range=[float(R.late_share_measured.min()), float(R.late_share_measured.max())],
                          corr_ratio=float(np.corrcoef(R.late_share_measured, R.late_share_ratio)[0, 1]),
                          spread_fleet_profile=float(R.late_share_fleet.std()),
                          west_bias_ratio_mean=float(W.late_bias_ratio_pct.mean()), west_bias_ratio_range=[float(W.late_bias_ratio_pct.min()), float(W.late_bias_ratio_pct.max())],
                          west_bias_fleet_mean=float(W.late_bias_fleet_pct.mean()),
                          mean_abs_bias_ratio=float(R.late_bias_ratio_pct.abs().mean()), mean_abs_bias_fleet=float(R.late_bias_fleet_pct.abs().mean()))
pd.set_option('display.width', 250); print(R.round(3).to_string()); print(json.dumps({k: v for k, v in OUT['orientation'].items() if k != 'rows'}, indent=1, default=float), flush=True)

# ---------------- (2) binding daylight interruptions ----------------
B19 = json.load(open('results_a31.json', encoding='utf-8'))['binding_intervals']
EV = []
for b in B19:
    if b['after_sunset']: continue
    ts = pd.Timestamp(b['time']); zones = b['zones_without_PV']
    units = [u for u in P.columns if int(u[1]) in zones]
    zero = (P[units].fillna(-1) <= 0) & P[units].notna()
    allz = zero.all(axis=1) & (H.G.fillna(0) > 50)
    # contiguous run of all-unit zero output (daylight) containing ts
    i = idx.get_loc(ts); a = i
    while a > 0 and allz.iloc[a - 1]: a -= 1
    e = i
    while e < len(idx) - 1 and allz.iloc[e + 1]: e += 1
    other = [u for u in P.columns if int(u[1]) not in zones]
    EV.append(dict(month=b['month'], binding=str(ts), zones=zones, units_stopped=int(zero.loc[ts].sum()), units_in_zones=len(units),
                   other_zone_output_kWh=float(P.loc[ts, other].sum()) if other else None,
                   start=str(idx[a] - pd.Timedelta(minutes=30)), end=str(idx[e]), hours=float((e - a + 1)/2),
                   import_kW=float(H.B.loc[ts]*2), ghi=float(H.G.loc[ts]), units_non_normal=int(ST.loc[idx[a]:idx[e], units].any().sum())))
EVT = pd.DataFrame(EV); EVT.to_csv('tab_inverter_interruptions.csv', index=False); print(EVT.to_string(), flush=True)
dz = (ghi >= 100) & (sp.apparent_zenith.values < 75)
Z = (P.fillna(-1) <= 0) & P.notna(); nz = Z[dz].sum(axis=1); nv = P[dz].notna().sum(axis=1)
OUT['interruptions'] = dict(events=EV, daylight_intervals=int(dz.sum()), all_units_zero=int(((nz == nv) & (nv >= 18)).sum()),
                            one_to_three_zero=int(((nz >= 1) & (nz <= 3)).sum()), four_or_more_not_all=int(((nz >= 4) & (nz < nv)).sum()))
json.dump(OUT, open('results_a33.json', 'w'), indent=1, default=float)
print('done')

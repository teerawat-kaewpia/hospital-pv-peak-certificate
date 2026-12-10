"""Step 19h: external test of the procedure on open data (Building Data Genome 2, BDG2; Miller et al., Sci. Data 2020).

Usage: python 19h_external_bdg2_hospitals.py <download_dir>
  <download_dir>/metadata.csv, electricity_cleaned.csv, weather.csv     BDG2 (CC BY 4.0), github.com/buds-lab/building-data-genome-project-2
  <download_dir>/nasa_power/<site>.csv                                  NASA POWER hourly ALLSKY/CLRSKY_SFC_SW_DWN and T2M, UTC, 2016-2017

The 11 health-care buildings of BDG2 with known coordinates and at least 85% valid hourly electricity data (Washington DC,
Minneapolis, London, Tempe) are analysed for 2016-2017 at hourly resolution with the steps of the hospital study:
  - rooftop PV is not metered in these buildings, so a 'present' PV system is simulated from the site's satellite GHI
    (NASA POWER; Erbs decomposition, Hay-Davies transposition, 10 deg tilt facing the equator, NOCT cell temperature,
    -0.40 %/degC) and sized to supply 20% of the annual load, close to the 20.6% of the hospital; gross load = metered load
    (the BDG2 meters record the building demand without PV); zero export at the building meter;
  - measured-data PV scaling at the present climate: peak timing, PV output in the net-peak hour, marginal peak and import
    reduction per added kWp (definition of step 19b);
  - +2 degC stress test with a gradient-boosting temperature-response model (temperature features shifted, humidity not),
    the monthly cap = present on-peak net peak at k = 1 (on-peak 09:00-22:00 on working days, as at the hospital);
  - exact certificate and critical PV scale per month (theta = 0, 1%, 5%), k*_imp and k*_peak, shaving power for the
    monthly cap at k = 1-6, and the power for a complete 3-h PV loss on the highest-load working day of each month;
  - sensitivity: PV shifted by -1 h and +1 h (time-stamp convention of BDG2), and a PV share of 10% and 30%.
BDG2 time stamps are local clock time (the BDG2 solar meters shift by about 1 h between winter and summer) and are taken as
hour beginning. Outputs: results_ext.json, tab_ext_bdg2.csv, tab_ext_bdg2_monthly.csv."""
import sys, os, json, numpy as np, pandas as pd, holidays, pvlib
from sklearn.ensemble import HistGradientBoostingRegressor
DIR = sys.argv[1] if len(sys.argv) > 1 else os.path.join('data', 'external_bdg2')
SITES = {'Rat': ('US/Eastern', 'US'), 'Hog': ('US/Central', 'US'), 'Mouse': ('Europe/London', 'GB'), 'Fox': ('US/Mountain', 'US')}
BLD = ['Rat_health_Guy', 'Rat_health_Shane', 'Rat_health_Gaye', 'Hog_health_Jenny', 'Hog_health_Hisako', 'Hog_health_Kesha',
       'Mouse_health_Modesto', 'Mouse_health_Justin', 'Mouse_health_Estela', 'Mouse_health_Ileana', 'Fox_health_Lorena']
DT, SHARE, KMAX = 2.0, 0.20, 6.0
META = pd.read_csv(os.path.join(DIR, 'metadata.csv')).set_index('building_id')
EL = pd.read_csv(os.path.join(DIR, 'electricity_cleaned.csv'), usecols=['timestamp'] + BLD, parse_dates=['timestamp']).set_index('timestamp')
WE = pd.read_csv(os.path.join(DIR, 'weather.csv'), parse_dates=['timestamp'])
assert all(EL[b].notna().mean() >= 0.85 for b in BLD)

def pv_profile(site):
    """Hourly PV output per kWp on the BDG2 local clock (hour beginning); returns the series and the POWER label check."""
    tz = SITES[site][0]; lat, lon = META[META.site_id == site][['lat', 'lng']].iloc[0]
    fn = os.path.join(DIR, 'nasa_power', site + '.csv')
    hdr = next(i for i, ln in enumerate(open(fn, encoding='utf-8', errors='replace')) if ln.startswith('YEAR,'))
    P = pd.read_csv(fn, skiprows=hdr)
    t = pd.to_datetime(dict(year=P.YEAR, month=P.MO, day=P.DY, hour=P.HR)).dt.tz_localize('UTC')
    ghi = P.ALLSKY_SFC_SW_DWN.where(P.ALLSKY_SFC_SW_DWN >= 0).values; clr = P.CLRSKY_SFC_SW_DWN.where(P.CLRSKY_SFC_SW_DWN >= 0).values; T = P.T2M.values
    loc = pvlib.location.Location(lat, lon)
    best = None                                                  # is the POWER hour label the start or the end of the hour?
    for off, lab in ((30, 'beginning'), (-30, 'ending')):
        z = loc.get_solarposition(pd.DatetimeIndex(t) + pd.Timedelta(minutes=off)).apparent_zenith.values
        r = np.corrcoef(np.nan_to_num(clr), np.clip(np.cos(np.radians(z)), 0, None))[0, 1]
        if best is None or r > best[0]: best = (r, off, lab)
    tm = pd.DatetimeIndex(t) + pd.Timedelta(minutes=best[1])
    sp = loc.get_solarposition(tm); g = pd.Series(np.nan_to_num(ghi), index=tm)
    dec = pvlib.irradiance.erbs(g.values, sp.zenith.values, tm)
    tilt, az = 10.0, (180.0 if lat >= 0 else 0.0)
    poa = pvlib.irradiance.get_total_irradiance(tilt, az, sp.apparent_zenith.values, sp.azimuth.values, dec['dni'], g.values, dec['dhi'],
                                                dni_extra=pvlib.irradiance.get_extra_radiation(tm).values, model='haydavies')['poa_global']
    poa = np.nan_to_num(np.asarray(poa)); tc = T + (45 - 20)/800*poa
    e = np.clip(poa/1000*(1 - 0.004*(tc - 25))*0.86, 0, None)    # kWh per kWp in the hour
    start = pd.DatetimeIndex(t) if best[2] == 'beginning' else pd.DatetimeIndex(t) - pd.Timedelta(hours=1)
    loc_idx = start.tz_convert(tz).tz_localize(None)
    s = pd.Series(e, index=loc_idx); s = s[~s.index.duplicated()]
    return s, dict(label=best[2], r=float(best[0]))

def weather(site):
    w = WE[WE.site_id == site].set_index('timestamp')[['airTemperature', 'dewTemperature']].sort_index()
    w = w[~w.index.duplicated()].reindex(EL.index).interpolate(limit=6, limit_area='inside').ffill().bfill()
    w['T24'] = w.airTemperature.rolling(24, min_periods=1).mean(); w['T72'] = w.airTemperature.rolling(72, min_periods=1).mean()
    return w

def analyse(b, pv_kwp, w, hol, shift=0, share=SHARE, model=None):
    L = EL[b].interpolate(limit=3, limit_area='inside')
    E1 = pv_kwp.shift(shift).reindex(L.index).fillna(0.0)
    ok = L.notna(); mon = L.index.to_period('M').astype(str)
    good = pd.Series(ok.values).groupby(mon).mean(); good = good[good >= 0.80].index
    keep = (ok & pd.Series(mon, index=L.index).isin(good)).values
    idx = L.index[keep]; Lv = L.values[keep]; mon = np.asarray(mon)[keep]
    kwp = share*Lv.sum()/E1.values[keep].sum(); E = E1.values[keep]*kwp
    hr = idx.hour.values; wd = (idx.dayofweek.values < 5) & ~np.array([d in hol for d in idx.date])
    on = wd & (hr >= 9) & (hr < 22)
    X = pd.DataFrame({'h': hr, 'dow': idx.dayofweek.values, 'wd': wd.astype(int), 'T': w.airTemperature.reindex(idx).values,
                      'T24': w.T24.reindex(idx).values, 'T72': w.T72.reindex(idx).values, 'Td': w.dewTemperature.reindex(idx).values})
    if model is None:
        tr = idx.year == 2016
        cv = HistGradientBoostingRegressor(max_iter=400, learning_rate=0.05, max_leaf_nodes=31, random_state=0).fit(X[tr], Lv[tr])
        pr = cv.predict(X[~tr]); cvr = float(np.sqrt(np.mean((pr - Lv[~tr])**2))/Lv[~tr].mean()*100)
        model = HistGradientBoostingRegressor(max_iter=400, learning_rate=0.05, max_leaf_nodes=31, random_state=0).fit(X, Lv)
    else: cvr = None
    Xw = X.copy(); Xw[['T', 'T24', 'T72']] += DT
    L2 = np.clip(Lv + model.predict(Xw) - model.predict(X), 0, None)
    def peaks(load, k): return pd.Series(np.clip(load - k*E, 0, None)[on]).groupby(mon[on]).max()
    CAP = peaks(Lv, 1.0)
    KS = np.round(np.arange(0, KMAX + 1e-9, 0.05), 2)
    a0 = {k: peaks(Lv, k).mean() for k in KS}; i0 = {k: np.clip(Lv - k*E, 0, None).sum() for k in KS}
    def marg(a, k): return float((a[round(k - 0.1, 2)] - a[k])/0.1/(a[0.0] - a[1.0])*100)
    a2 = {k: peaks(L2, k).mean() for k in KS}; i2 = {k: np.clip(L2 - k*E, 0, None).sum() for k in KS}
    kimp = next((k for k in KS if i2[k] <= i0[1.0]), np.inf); kpk = next((k for k in KS if a2[k] <= a0[1.0]), np.inf)
    s = pd.DataFrame({'g': np.clip(Lv, 0, None), 'n': np.clip(Lv - E, 0, None), 'E': E, 'h': hr, 'm': mon})[on]
    G = s.loc[s.groupby('m').g.idxmax()]; N = s.loc[s.groupby('m').n.idxmax()]
    def classes(load, theta):
        e = np.where(E <= theta*kwp, 0.0, E); out = {}
        for m in CAP.index:
            sel = on & (mon == m); l, ee, C = load[sel], e[sel], CAP[m]; ex = l > C + 1e-9
            out[m] = 1.0 if not ex.any() else (np.inf if (ee[ex] <= 0).any() else max(1.0, float(((l[ex] - C)/ee[ex]).max())))
        return pd.Series(out)
    def cls(kc): return kc.map(lambda v: 'feasible' if v <= KMAX else ('limited' if np.isfinite(v) else 'infeasible')).value_counts().to_dict()
    kc0 = classes(L2, 0.0)
    req = lambda k: np.where(on, np.clip(np.clip(L2 - k*E, 0, None) - CAP.reindex(mon).values, 0, None), 0.0)
    PK = {k: float(req(k).max()) for k in (1.0, 2.0, 3.0, 4.0, 6.0)}
    dayL = pd.Series(np.where(on, L2, 0)).groupby(idx.date).sum(); Pfull = 0.0
    dser = pd.Series(idx.date)
    for m in CAP.index:
        days = [d for d in dayL.index if str(pd.Timestamp(d).to_period('M')) == m and dayL[d] > 0]
        if not days: continue
        db = max(days, key=lambda d: dayL[d]); sel = (dser == db).values & on & (hr >= 11) & (hr <= 20)
        if sel.any(): Pfull = max(Pfull, float((L2[sel] - CAP[m]).max()))
    gp2 = float(peaks(L2, 0.0).mean())
    curve = {str(k): float(req(k).max())/gp2 for k in (1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0)}
    mo = idx.month.values; win, smr = np.isin(mo, [12, 1, 2]), np.isin(mo, [6, 7, 8])
    out = dict(building=b, months=int(len(CAP)), kwp=float(kwp), cv_rmse_2017_pct=cvr, mean_gross_peak_dT2_kW=gp2, shaving_curve=curve,
               increment_winter_pct=float((L2 - Lv)[win].mean()/Lv[win].mean()*100), increment_summer_pct=float((L2 - Lv)[smr].mean()/Lv[smr].mean()*100),
               annual_load_MWh=float(Lv.sum()/len(np.unique(idx.year))/1e3), mean_gross_peak_kW=float(a0[0.0]),
               peak_red_pct_k1=float((1 - a0[1.0]/a0[0.0])*100), imp_red_pct_k1=float((1 - i0[1.0]/i0[0.0])*100),
               gross_peak_hour_median=float(np.median(G.h)), net_peak_hour_median=float(np.median(N.h)),
               net_peak_later=int((N.h.values > G.h.values).sum()),
               pv_at_net_peak_median_pct=float(np.median(N.E.values/kwp*100)), pv_at_gross_peak_median_pct=float(np.median(G.E.values/kwp*100)),
               marginal_peak_pct={str(k): marg(a0, k) for k in (1.0, 2.0, 3.0)}, marginal_import_pct={str(k): marg(i0, k) for k in (1.0, 2.0, 3.0)},
               dT2_increment_mean_pct=float((L2.sum()/Lv.sum() - 1)*100), dT2_mean_gross_peak_change_pct=float((gp2/a0[0.0] - 1)*100),
               k_imp=float(kimp), k_peak=float(kpk),
               classes_theta0=cls(kc0), classes_theta1=cls(classes(L2, 0.01)), classes_theta5=cls(classes(L2, 0.05)),
               infeasible_present_climate=int(np.isinf(classes(Lv, 0.0)).sum()),
               kcrit_median_feasible=float(np.median(kc0[kc0 <= KMAX])) if (kc0 <= KMAX).any() else None,
               shaving_kW=PK, shaving_k6_over_k2=(PK[6.0]/PK[2.0] if PK[2.0] > 0 else None),
               phi_flex_k2=PK[2.0]/gp2, phi_flex_k6=PK[6.0]/gp2, P_complete_loss_kW=Pfull, phi_complete=Pfull/gp2)
    mrows = [dict(building=b, month=m, cap_kW=float(CAP[m]), k_crit=float(kc0[m])) for m in CAP.index]
    return out, mrows, model

RES, MROWS, SENS, LAB = [], [], [], {}
for b in BLD:
    site = META.loc[b, 'site_id']; pv, chk = pv_profile(site); LAB[site] = chk
    w = weather(site); yrs = [2016, 2017]
    hol = holidays.US(years=yrs) if SITES[site][1] == 'US' else holidays.UK(years=yrs)
    r, mr, mdl = analyse(b, pv, w, hol); r.update(site=site, use=META.loc[b, 'sub_primaryspaceusage'], sqm=float(META.loc[b, 'sqm']))
    RES.append(r); MROWS += mr
    for sh in (-1, 1):
        s_, _, _ = analyse(b, pv, w, hol, shift=sh, model=mdl)
        SENS.append(dict(building=b, case=f'PV shift {sh:+d} h', infeasible=s_['classes_theta0'].get('infeasible', 0), marginal_k2=s_['marginal_peak_pct']['2.0'], phi_flex_k2=s_['phi_flex_k2'], phi_flex_k6=s_['phi_flex_k6']))
    for shr in (0.10, 0.30):
        s_, _, _ = analyse(b, pv, w, hol, share=shr, model=mdl)
        SENS.append(dict(building=b, case=f'PV share {int(shr*100)}%', infeasible=s_['classes_theta0'].get('infeasible', 0), marginal_k2=s_['marginal_peak_pct']['2.0'], phi_flex_k2=s_['phi_flex_k2'], phi_flex_k6=s_['phi_flex_k6']))
    # group: flexibility-limited if the shaving power at k = 6 stays >= 0.10 of the mean gross peak and >= 0.9 of its value at
    # k = 2 in the reference and all four sensitivity cases; PV-responsive if it is <= 0.06 in all five; otherwise unclear
    cases = [(r['phi_flex_k2'], r['phi_flex_k6'])] + [(s['phi_flex_k2'], s['phi_flex_k6']) for s in SENS if s['building'] == b]
    if r['cv_rmse_2017_pct'] > 30: grp = 'excluded'
    elif all(f6 >= 0.10 and f6 >= 0.9*f2 for f2, f6 in cases): grp = 'flexibility-limited'
    elif all(f6 <= 0.06 for f2, f6 in cases): grp = 'PV-responsive'
    else: grp = 'unclear'
    r.update(group=grp, separately_metered=[u for u in ('chilledwater', 'steam', 'hotwater') if META.loc[b, u] == 'Yes'],
             heating_type=None if pd.isna(META.loc[b, 'heatingtype']) else str(META.loc[b, 'heatingtype']))
    print(b, grp, {k: r[k] for k in ('months', 'net_peak_hour_median', 'marginal_peak_pct', 'classes_theta0', 'phi_flex_k2', 'phi_flex_k6', 'phi_complete', 'k_peak', 'cv_rmse_2017_pct')}, flush=True)
T = pd.DataFrame([{**{k: v for k, v in r.items() if not isinstance(v, dict)},
                   **{f'marg_peak_k{k[0]}': v for k, v in r['marginal_peak_pct'].items()},
                   **{f'{c}_t0': r['classes_theta0'].get(c, 0) for c in ('feasible', 'limited', 'infeasible')},
                   **{f'infeasible_t{t}': r[f'classes_theta{t}'].get('infeasible', 0) for t in (1, 5)},
                   **{f'shave_k{int(k)}': v for k, v in r['shaving_kW'].items()}} for r in RES])
T.to_csv('tab_ext_bdg2.csv', index=False); pd.DataFrame(MROWS).to_csv('tab_ext_bdg2_monthly.csv', index=False)
json.dump(dict(power_label_check=LAB, buildings=RES, sensitivity=SENS), open('results_ext.json', 'w'), indent=1, default=float)
print(pd.DataFrame(SENS).round(3).to_string()); print('POWER label check', LAB); print('done')

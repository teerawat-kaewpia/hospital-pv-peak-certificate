"""Step 25: Figs. 5-10 of the article (PV-only feasibility boundary, minimum flexibility requirement, extreme-dropout stress, monthly
feasibility with the exact certificate, planning frontier, power-energy adequacy and model consensus) from results_a23,
a25, a26, a28 and a29."""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt, matplotlib.axes, re
# Panels carry only a bold letter, (a), (b), ...; the panel description belongs in the caption (Applied Energy guide).
_set_title = matplotlib.axes.Axes.set_title
def _panel_label(self, label, *a, **k):
    m = re.match(r'^\(([a-z])\)', str(label))
    if m: return _set_title(self, f'({m.group(1)})', loc='center', fontsize=10, fontweight='bold')
    return _set_title(self, label, *a, **k)
matplotlib.axes.Axes.set_title = _panel_label
R = json.load(open('results_a23.json', encoding='utf-8'))
C = ['#2a78d6', '#eb6834', '#1baf7a', '#eda100', '#4a3aa7', '#e87ba4']          # model families (as in Fig. 7)
SEQ = {0.0: '#a8a7a2', 1.0: '#f2b38e', 2.0: '#e0662f', 3.0: '#8f3310'}            # warming levels, light to dark
INK, MUTED = '#2b2a27', '#6b6a66'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.grid': True, 'grid.color': '#e6e5e1', 'grid.linewidth': 0.6, 'legend.frameon': False})
D0 = R['D0']; REFN = 'GBM, monotone (reference)'; fams = list(R['families'].keys())

# ---------------- Fig. 5: PV-only response and asymptotic floor ----------------
f, ax = plt.subplots(1, 2, figsize=(9.0, 3.7), gridspec_kw={'wspace': 0.30})
cv = R['curves_reference']; k = np.array(cv['k'])
for dT in (0.0, 1.0, 2.0, 3.0):
    c = SEQ[dT]; y = np.array(cv[str(dT)]); fl = R['families'][REFN][str(dT)]['D_inf']
    ax[0].plot(k, y, color=c, lw=2, label=f'+{dT:g} °C')
    ax[0].plot([k[0], k[-1]], [fl, fl], color=c, lw=1, ls=':')
    ax[0].text(k[-1] + 0.08, y[-1] + (-22 if dT == 3.0 else 0), 'present' if dT == 0 else f'+{dT:g} °C', va='center', fontsize=7, color=INK)
ax[0].axhline(D0, color=INK, lw=1.1, ls='--')
ax[0].text(1.05, D0 + 14, 'present mean peak $D_0$ = %.0f kW' % D0, fontsize=7, color=INK)
ax[0].text(1.05, R['families'][REFN]['0.0']['D_inf'] + 12, 'dotted: floor $D_\\infty$ (k → ∞)', fontsize=7, color=MUTED)
ax[0].set_xlim(1, 6.6); ax[0].set_xlabel('PV scale factor k (× 2.51 MWp)'); ax[0].set_ylabel('Mean monthly 30-min on-peak net peak (kW)')
ax[0].set_title('(a) Reference model', loc='left', fontsize=9)
dts = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0]
for i, n in enumerate(fams):
    y = [R['families'][n][str(d)]['D_inf'] - D0 for d in dts]
    ax[1].plot(dts, y, color=C[i], lw=2.4 if n == REFN else 1.3, marker='o', ms=3.5, label=n)
ax[1].axhline(0, color=INK, lw=1.1, ls='--')
ax[1].text(3.0, 10, 'floor = present mean peak', fontsize=7, color=INK, ha='right', va='bottom')
ax[1].set_ylim(-420, 60); ax[1].set_xticks([0, 1, 2, 3]); ax[1].set_xlabel('Warming ΔT (°C)')
ax[1].set_ylabel('Floor margin $D_\\infty - D_0$ (kW)'); ax[1].set_title('(b) Six load-model families', loc='left', fontsize=9)
ax[1].legend(fontsize=6.5, loc='upper left', bbox_to_anchor=(0.0, 0.86))
f.savefig('fig_feasibility.png', bbox_inches='tight', dpi=1000); plt.close(f)

# ---------------- Fig. 6: minimum flexibility requirement ----------------
f = plt.figure(figsize=(9.0, 7.6)); gs = f.add_gridspec(2, 2, hspace=0.62, wspace=0.28)
a, b, c = f.add_subplot(gs[0, 0]), f.add_subplot(gs[0, 1]), f.add_subplot(gs[1, :])
S = R['surface']; KG = np.array(S['average']['k']); DG = S['average']['dT']
lo = np.min([R['family_surface'][f'{n}|2.0']['monthly'] for n in fams], axis=0)
hi = np.max([R['family_surface'][f'{n}|2.0']['monthly'] for n in fams], axis=0)
a.fill_between(KG, lo, hi, color=SEQ[2.0], alpha=0.15, lw=0, label='monthly cap, +2 °C, six families')
for dT in (1.0, 2.0, 3.0):
    i = DG.index(dT)
    a.plot(KG, S['monthly']['P'][i], color=SEQ[dT], lw=2, label=f'monthly cap, +{dT:g} °C')
    a.plot(KG, S['average']['P'][i], color=SEQ[dT], lw=1.3, ls='--', label=f'annual average, +{dT:g} °C')
    b.plot(KG, S['monthly']['event_days'][i], color=SEQ[dT], lw=2)
    b.plot(KG, S['average']['event_days'][i], color=SEQ[dT], lw=1.3, ls='--')
a.set_xlabel('PV scale factor k'); a.set_ylabel('Minimum shaving power (kW)'); a.set_xlim(1, 6); a.set_ylim(0, None)
a.set_title('(a) Shaving power needed besides PV', loc='left', fontsize=9)
hs, ls_ = a.get_legend_handles_labels(); order = [1, 3, 5, 2, 4, 6, 0]
f.legend([hs[i] for i in order], [ls_[i] for i in order], fontsize=7, ncol=3, loc='upper center', bbox_to_anchor=(0.5, 0.535))
b.set_xlabel('PV scale factor k'); b.set_ylabel('Days with shaving per year'); b.set_xlim(1, 6); b.set_ylim(0, None)
b.set_title('(b) Days with shaving per year', loc='left', fontsize=9)
P = R['profile_dT2']; h = np.array(P['hour']) + 0.25
c.axvspan(9, 22, color='#f3f2ee', lw=0, zorder=0); c.text(21.9, 2950, 'on-peak 09:00–22:00', fontsize=7, color=MUTED, ha='right')
c.plot(h, P['L_k1'], color=INK, lw=1.2, ls=':', label='gross load (+2 °C)')
for kk, col in ((1, '#a8a7a2'), (2, '#2a78d6'), (4, '#4a3aa7')):
    c.plot(h, P[f'G_k{kk}'], color=col, lw=2 if kk == 2 else 1.3, label=f'net import, k = {kk}')
c.plot(h, P['E_k2'], color='#eda100', lw=1.3, label='PV output, k = 2')
c.axhline(P['cap'], color=INK, lw=1.1, ls='--'); c.text(0.3, P['cap'] + 40, 'monthly cap (present peak of the month)', fontsize=7, color=INK)
G2 = np.array(P['G_k2']); on_ = (h > 9) & (h < 22)
c.fill_between(h, P['cap'], G2, where=on_ & (G2 > P['cap']), color='#2a78d6', alpha=0.25, lw=0, label='shaving needed, k = 2')
c.set_xlim(0, 24); c.set_xticks(range(0, 25, 3)); c.set_xlabel('Hour of day'); c.set_ylabel('Power (kW, 30-min mean)'); c.set_ylim(0, None)
c.set_title(f"(c) Day with the largest requirement at +2 °C and k = 2 ({P['day']})", loc='left', fontsize=9)
c.legend(fontsize=6.8, ncol=3, loc='upper left', bbox_to_anchor=(0.0, -0.17))
f.savefig('fig_flex.png', bbox_inches='tight', dpi=1000); plt.close(f); print('ok')

# ---------------- Fig. 7: robustness to extreme PV dropouts (results_a25.json) ----------------
import pandas as pd
T = pd.DataFrame(json.load(open('results_a25.json', encoding='utf-8'))['stress']); T = T[T.dT == 2.0]
DEP = {0.0: ('recorded data', '#a8a7a2'), 0.5: ('d = 0.50', '#9ec5f0'), 0.75: ('d = 0.75', '#5b9be3'), 0.9: ('d = 0.90', '#2a78d6'), 1.0: ('d = 1.00', '#173f73')}
f = plt.figure(figsize=(9.6, 8.6)); gs = f.add_gridspec(2, 3, height_ratios=[1, 1.35], hspace=0.62, wspace=0.36)
ax = [f.add_subplot(gs[0, i]) for i in range(3)]; axd = f.add_subplot(gs[1, :])
for dp, (lab, col) in DEP.items():
    s = T[(T.n == 0)] if dp == 0 else T[(T.n == 1) & (T.depth == dp) & (T.dur_h == 3.0)]
    ax[0].plot(s.k, s.P_B_kW, color=col, lw=2, marker='o', ms=4, label=lab)
    if dp > 0:
        s2 = T[(T.n == 1) & (T.depth == dp) & (T.k == 2.0)].sort_values('dur_h')
        ax[1].plot(s2.dur_h, s2.E_B_kWh/1e3, color=col, lw=2, marker='o', ms=4)
e0 = float(T[(T.n == 0) & (T.k == 2.0)].E_B_kWh.iloc[0])/1e3
ax[1].axhline(e0, color='#a8a7a2', lw=2); ax[1].text(1.0, e0 - 0.12, 'recorded data', fontsize=7, color=INK, va='top')
ax[0].set_xlabel('PV scale factor k'); ax[0].set_ylabel('Battery power $P_B$ (kW)'); ax[0].set_ylim(0, None); ax[0].set_xticks([1, 2, 4, 6])
ax[0].set_title('(a) Power, 3-h dropout', loc='left', fontsize=9)
hs, ls_ = ax[0].get_legend_handles_labels(); f.legend(hs, [l if l == 'recorded data' else 'dropout depth ' + l for l in ls_], fontsize=7.5, ncol=5, loc='upper center', bbox_to_anchor=(0.5, 0.555))
ax[1].set_xlabel('Dropout duration D (h)'); ax[1].set_ylabel('Battery energy $E_B$ (MWh)'); ax[1].set_xticks([1, 2, 3, 4]); ax[1].set_ylim(0, None)
ax[1].set_title('(b) Energy at k = 2', loc='left', fontsize=9)
w = 0.2; ks = [1.0, 2.0, 4.0, 6.0]
for j, dp in enumerate([0.5, 0.75, 0.9, 1.0]):
    s = T[(T.n == 1) & (T.depth == dp) & (T.dur_h == 3.0)].set_index('k').reindex(ks)
    ax[2].bar(np.arange(4) + (j - 1.5)*w, s.months_unmet, width=w*0.9, color=DEP[dp][1], label=DEP[dp][0])
ax[2].set_xticks(range(4)); ax[2].set_xticklabels([f'k = {k:g}' for k in ks]); ax[2].set_ylim(0, 42); ax[2].set_ylabel('Months with the cap exceeded (of 42)')
ax[2].set_title('(c) Battery sized on recorded data', loc='left', fontsize=9); ax[2].grid(axis='x', visible=False)
MP = pd.DataFrame(json.load(open('results_a26.json', encoding='utf-8'))['map']); MP = MP[MP.k == 2.0]
tests = [(d, D) for d in (0.5, 0.75, 0.9, 1.0) for D in (1.0, 2.0, 3.0, 4.0)]
designs = ['historical'] + [f'd={d:g}, D={D:g} h' for d, D in tests]
Z = np.array([[MP[(MP.design == g) & (MP.test_d == d) & (MP.test_D == D)].months.iloc[0] for g in designs] for d, D in tests])
im = axd.imshow(Z, cmap='Reds', vmin=0, vmax=42, aspect='auto')
for i in range(Z.shape[0]):
    for j in range(Z.shape[1]):
        axd.text(j, i, f'{Z[i, j]:.0f}', ha='center', va='center', fontsize=5.5, color='white' if Z[i, j] > 25 else INK)
axd.set_xticks(range(len(designs))); axd.set_xticklabels(['historical'] + [f'{d:g} / {D:g} h' for d, D in tests], rotation=60, ha='right', fontsize=6.5)
axd.set_yticks(range(len(tests))); axd.set_yticklabels([f'{d:g} / {D:g} h' for d, D in tests], fontsize=6.5)
axd.set_xlabel('Battery sized for (depth d / duration D)'); axd.set_ylabel('Tested dropout (d / D)'); axd.grid(False)
axd.set_title('(d) Months with the cap exceeded (of 42), +2 °C, k = 2', loc='left', fontsize=9)
plt.colorbar(im, ax=axd, shrink=0.8, pad=0.01, label='Months exceeded')
f.savefig('fig_dropout.png', bbox_inches='tight', dpi=1000); plt.close(f); print('ok fig10')

# ---------------- Figs. 8 and 9: planning frontier (results_a28.json, step 18) ----------------
import os
if os.path.exists('results_a28.json'):
    MF = pd.read_csv('tab_monthly_feasibility.csv', dtype={'month': str}); FR = pd.DataFrame(json.load(open('results_a28.json', encoding='utf-8'))['frontier'])
    EXACT = os.path.exists('tab_exact_kcrit.csv')          # step 19: exact critical scale and infeasibility certificate
    if EXACT:
        MF = pd.read_csv('tab_exact_kcrit.csv', dtype={'month': str}).rename(columns={'k_exact': 'k_crit'})
        STC = {'PV-feasible': '#2a78d6', 'PV-limited': '#eda100', 'PV-infeasible': '#c23b22'}
    else:
        STC = {'PV-feasible': '#2a78d6', 'PV-limited': '#eda100', 'boundary': '#a8a7a2', 'PV-infeasible': '#c23b22'}
    f = plt.figure(figsize=(9.6, 6.4)); gs = f.add_gridspec(1, 2, width_ratios=[1.35, 1], wspace=0.32)
    a = f.add_subplot(gs[0, 0]); b = f.add_subplot(gs[0, 1])
    sub = MF[(MF.theta == 0.0) & (MF.dT > 0)]; months = sorted(sub.month.unique()); dts = [1.0, 2.0, 3.0]
    def klab(v):
        if v != v or v == np.inf: return '∞' if EXACT else '>6'
        return f'{v:.2f}' if v <= 6 else f'{v:.1f}'
    for j, dT in enumerate(dts):
        s = sub[sub.dT == dT].set_index('month')
        for i, m in enumerate(months):
            r = s.loc[m]; a.add_patch(plt.Rectangle((j - 0.45, i - 0.45), 0.9, 0.9, color=STC[r.status], alpha=0.85, lw=0))
            if EXACT and abs(r.floor_kW - r.cap_kW) <= 0.5:      # floor within 0.5 kW of the cap: boundary case, outlined
                a.add_patch(plt.Rectangle((j - 0.45, i - 0.45), 0.9, 0.9, fill=False, ec=INK, lw=1.4))
            a.text(j, i, klab(r.k_crit), ha='center', va='center', fontsize=5.6, color='white')
    a.set_xlim(-0.6, len(dts) - 0.4); a.set_ylim(len(months) - 0.5, -0.5); a.set_xticks(range(len(dts))); a.set_xticklabels([f'+{d:g} °C' for d in dts])
    a.set_yticks(range(len(months))); a.set_yticklabels(months, fontsize=5.6); a.grid(False)
    a.set_title('(a) Exact critical PV scale $k_m^{*}$ per month (θ = 0)' if EXACT else '(a) Critical PV scale $k_m^{crit}$ per month (θ = 0)', loc='left', fontsize=9)
    for lab, col in STC.items(): a.plot([], [], 's', color=col, label=lab)
    if EXACT: a.plot([], [], 's', mfc='none', mec=INK, mew=1.4, label='floor within 0.5 kW of cap')
    a.legend(fontsize=6.8, loc='upper center', bbox_to_anchor=(0.5, -0.03), ncol=2 if EXACT else 4)
    cnt = MF[MF.dT > 0].groupby(['dT', 'theta']).status.value_counts().unstack(fill_value=0)
    x = 0; ticks = []; labs = []
    for dT in dts:
        for th in (0.0, 0.01, 0.05):
            r = cnt.loc[(dT, th)] if (dT, th) in cnt.index else pd.Series(dtype=float); bottom = 0
            for st_, col in STC.items():
                v = float(r.get(st_, 0)); b.bar(x, v, bottom=bottom, color=col, width=0.8, edgecolor='white', lw=0.6); bottom += v
            ticks.append(x); labs.append(f'{th*100:g}%'); x += 1
        x += 0.6
    b.set_xticks(ticks); b.set_xticklabels(labs, fontsize=6.8); b.grid(axis='x', visible=False); b.set_axisbelow(True); b.set_ylabel('Months (of 42)'); b.set_ylim(0, 42)
    for i, dT in enumerate(dts): b.text(i*3.6 + 1, -3.4, f'+{dT:g} °C', ha='center', fontsize=8)
    b.set_xlabel('Low-PV threshold θ\n(% of zone rating, present-fleet output)', labelpad=20); b.set_title('(b) Months in each class', loc='left', fontsize=9)
    f.savefig('fig_monthly_feasibility.png', bbox_inches='tight', dpi=1000); plt.close(f)

    LEV = {'recorded events': ('#a8a7a2', '-'), 'd = 0.90, D = 3 h': ('#2a78d6', '-'), 'd = 1.00, D = 3 h': ('#173f73', '-')}
    f, ax = plt.subplots(2, 2, figsize=(9.0, 7.0), gridspec_kw={'hspace': 0.42, 'wspace': 0.3}); ax = ax.ravel()
    s2 = FR[FR.dT == 2.0]
    for lev, (col, ls) in LEV.items():
        g = s2[s2.level == lev].sort_values('k')
        ax[0].plot(g.k, g.P_B_kW, color=col, lw=2, marker='o', ms=4, label=lev); ax[1].plot(g.k, g.E_B_kWh/1e3, color=col, lw=2, marker='o', ms=4)
    g = s2[s2.level == 'recorded events'].sort_values('k')
    ax[2].plot(g.k, g.grid_import_GWh_yr, color=INK, lw=2, marker='o', ms=4)
    ax[0].set_ylabel('Battery power $P_B$ (kW)'); ax[1].set_ylabel('Battery energy $E_B$ (MWh)'); ax[2].set_ylabel('Annual grid import (GWh yr$^{-1}$)')
    for i, t in enumerate(['(a) Power, +2 °C', '(b) Energy, +2 °C', '(c) Annual grid import, +2 °C']):
        ax[i].set_xlabel('PV scale factor k'); ax[i].set_title(t, loc='left', fontsize=9); ax[i].set_ylim(0, None)
    ax[0].legend(fontsize=7, loc='lower left', bbox_to_anchor=(0.02, 0.30))
    DTC = {1.0: '#f2b38e', 2.0: '#e0662f', 3.0: '#8f3310'}
    for dT, col in DTC.items():
        for lev, ls in (('recorded events', '-'), ('d = 0.90, D = 3 h', '--')):
            g = FR[(FR.dT == dT) & (FR.level == lev)].sort_values('k')
            ax[3].plot(g.phi_PV, g.phi_flex, color=col, ls=ls, lw=1.8, marker='o', ms=3, label=f'+{dT:g} °C, {"recorded" if lev.startswith("rec") else "d = 0.90, 3 h"}')
    ax[3].set_xlabel(r'PV ratio $\phi_{PV}$ = k $P_{STC}$ / gross peak'); ax[3].set_ylabel(r'Flexibility ratio $\phi_{flex}$ = $P_B$ / gross peak')
    ax[3].set_title('(d) Dimensionless requirement', loc='left', fontsize=9); ax[3].set_ylim(0, None); ax[3].legend(fontsize=6.3, ncol=2, loc='upper center', bbox_to_anchor=(0.5, -0.2))
    f.savefig('fig_frontier.png', bbox_inches='tight', dpi=1000); plt.close(f); print('ok figs 11-12')

# ---------------- Fig. 10: power-energy adequacy frontier and model consensus (results_a29.json, step 19) ----------------
if os.path.exists('results_a29.json') and os.path.exists('results_a28.json'):
    R29 = json.load(open('results_a29.json', encoding='utf-8')); AD = pd.DataFrame(R29['adequacy'])
    RB = pd.DataFrame(json.load(open('results_a28.json', encoding='utf-8'))['robust']); RB = RB[RB.k == 2.0]
    f = plt.figure(figsize=(9.8, 5.6)); gs = f.add_gridspec(1, 2, width_ratios=[1.25, 1], wspace=0.30)
    a = f.add_subplot(gs[0, 0]); b = f.add_subplot(gs[0, 1])
    PG = sorted(AD.P_B_kW.unique()); EG = sorted(AD.E_B_kWh.unique())
    Z = AD.pivot(index='E_B_kWh', columns='P_B_kW', values='UB_members_failing').loc[EG, PG].values
    dP, dE = PG[1] - PG[0], EG[1] - EG[0]
    im = a.pcolormesh(np.r_[PG, PG[-1] + dP] - dP/2, (np.r_[EG, EG[-1] + dE] - dE/2)/1e3, Z, cmap='Greys', vmin=0, vmax=32, shading='flat')
    # exact boundary of the region adequate for the design event (step 19j): no energy suffices below the design power,
    # E_B,min(P_B) above it (the grid of the map is too coarse for a contour)
    DF = pd.read_csv('tab_adequacy_design_frontier.csv').sort_values('P_B_kW'); PD0 = float(DF.P_B_kW.iloc[0])
    a.plot([PD0, PD0], [DF.E_B_min_kWh.iloc[0]/1e3, EG[-1]/1e3 + dE/2e3], color='#2a78d6', lw=1.8)
    a.plot(DF.P_B_kW, DF.E_B_min_kWh/1e3, color='#2a78d6', lw=1.8, label='adequate for the design event (d = 0.90, 3 h)')
    EM = pd.DataFrame(R29['E_min']); PUB = R29['P_UB_max_excess']
    EMv = EM[EM.P_B_kW <= PG[-1] + dP/2]
    a.plot(EMv.P_B_kW, EMv.E_B_min_kWh/1e3, color='#c23b22', lw=2, marker='o', ms=3.5, label='$E_{B,min}(P_B)$ over $U_B$')
    a.plot([PUB, PUB], [EM.E_B_min_kWh.max()/1e3, EG[-1]/1e3 + dE/2e3], color='#c23b22', lw=2)
    a.text(PG[0] - dP/2 + 25, 0.32, f'$P_B$ < {PUB:,.0f} kW:\nno energy suffices for all of $U_B$', ha='left', va='bottom', fontsize=6.8, color='white')
    MK = [('Historical (recorded events)', 'historical', 'o'), ('Dropout-aware (d = 0.90, D = 3 h)', 'dropout-aware / robust $U_A$', 's'),
          ('Screening rule, Eq. (16)', 'rule, Eq. (16)', '^'), ('Screening rule + 16% power margin', 'rule + 16%', 'v'),
          ('Robust over U_B (d <= 1.00, D <= 4 h)', 'robust $U_B$', 'D')]
    for key, lab, mk in MK:
        r = RB[RB.design == key].iloc[0]
        a.plot(r.P_B_kW, r.E_B_kWh/1e3, mk, color='#eda100', mec=INK, mew=0.8, ms=7, label=lab, zorder=5)
    a.set_xlim(PG[0] - dP/2, PG[-1] + dP/2); a.set_ylim(0.25, EG[-1]/1e3 + dE/2e3)
    a.set_xlabel('Battery power $P_B$ (kW)'); a.set_ylabel('Battery energy $E_B$ (MWh)'); a.grid(False)
    a.set_title('(a) Power-energy adequacy, +2 °C, k = 2', loc='left', fontsize=9)
    a.legend(fontsize=6.3, loc='upper center', bbox_to_anchor=(0.5, -0.13), ncol=2)
    plt.colorbar(im, ax=a, shrink=0.75, pad=0.01, label='$U_B$ members with the cap exceeded (of 32)')
    CT = pd.read_csv('tab_model_consensus.csv', dtype={'month': str})
    AM = CT.groupby(['dT', 'theta', 'month']).infeasible.sum().rename('n').reset_index()
    REFI = CT[CT.model.str.contains('reference')].set_index(['dT', 'theta', 'month']).infeasible
    cols = [(dT, th) for th in (0.0, 0.05) for dT in (1.0, 2.0, 3.0)]; months = sorted(AM.month.unique())
    M2 = np.array([[AM[(AM.dT == dT) & (AM.theta == th) & (AM.month == m)].n.iloc[0] for (dT, th) in cols] for m in months])
    im2 = b.imshow(M2, cmap='Reds', vmin=0, vmax=6, aspect='auto')
    for i, m in enumerate(months):
        for j, (dT, th) in enumerate(cols):
            if M2[i, j] > 0: b.text(j, i, f'{M2[i, j]:.0f}', ha='center', va='center', fontsize=5.4, color='white' if M2[i, j] > 3 else INK)
            if REFI[(dT, th, m)]: b.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, ec=INK, lw=0.9))
    b.set_xticks(range(len(cols))); b.set_xticklabels([f'+{dT:g} °C\nθ = {th*100:g}%' for dT, th in cols], fontsize=6.5)
    b.set_yticks(range(len(months))); b.set_yticklabels(months, fontsize=5.4); b.grid(False)
    b.set_title('(b) Families (of 6) with the month PV-infeasible', loc='left', fontsize=9)
    b.text(0.0, -0.075, 'outlined: PV-infeasible under the reference model', transform=b.transAxes, fontsize=6.5, color=INK, va='top')
    f.savefig('fig_adequacy_consensus.png', bbox_inches='tight', dpi=1000); plt.close(f); print('ok fig13')

# ---------------- Fig. 11: second building (university, step 19b) compared with the hospital ----------------
if os.path.exists('results_uni.json') and os.path.exists('tab_uni_scaling.csv'):
    RU = json.load(open('results_uni.json', encoding='utf-8')); US = pd.read_csv('tab_uni_scaling.csv')
    HS = pd.read_csv('tab_measured_scaling_fine.csv'); HU, UNI = '#c23b22', '#2a78d6'
    f, ax = plt.subplots(2, 2, figsize=(8.6, 7.0), gridspec_kw={'wspace': 0.34, 'hspace': 0.50}); ax = ax.ravel()
    a = ax[0]; hs = HS.dropna(subset=['m_peak_rel'])
    a.plot(hs.k, hs.m_peak_rel, color=HU, lw=2, label='Hospital (2023-2026)')
    us = US.set_index('k').mean_peak_kW; base = us[0.0] - us[1.0]
    mk = [(k, (us[round(k - 0.1, 2)] - us[k]) / 0.1 / base * 100) for k in us.index if k >= 0.1 and round(k - 0.1, 2) in us.index]
    a.plot([m[0] for m in mk], [m[1] for m in mk], color=UNI, lw=2, label='University (2025)')
    a.axvline(1, color=MUTED, lw=0.8, ls=':'); a.set_xlim(0, 4); a.set_ylim(0, None)
    a.set_xlabel('PV scale factor k'); a.set_ylabel('Peak reduction per added kWp\n(% of present-fleet average)'); a.legend(fontsize=7, loc='upper right')
    a.set_title('(a)', loc='left')
    b = ax[1]; EXH = pd.read_csv('tab_exact_kcrit.csv'); eh = EXH[(EXH.dT == 2.0) & (EXH.theta == 0.0)].status.value_counts()
    cases = [('Hospital\n+2 °C', eh, 42)]
    for g in RU['monthly_status']:
        if g['g'] in (0.1, 0.2): cases.append((f"University\n+{g['g']*100:.0f}% load", pd.Series({k: v for k, v in g.items() if k != 'g'}), 12))
    STC = {'PV-feasible': '#2a78d6', 'PV-limited': '#eda100', 'PV-infeasible': '#c23b22'}
    for i, (lab, cnt, n) in enumerate(cases):
        bottom = 0
        for st, col in STC.items():
            v = 100 * float(cnt.get(st, 0)) / n; b.bar(i, v, bottom=bottom, color=col, width=0.6, edgecolor='white', lw=0.6, label=st if i == 0 else None); bottom += v
    b.set_xticks(range(len(cases))); b.set_xticklabels([c[0] for c in cases], fontsize=7); b.set_ylim(0, 100); b.set_ylabel('Months (%)')
    b.grid(axis='x', visible=False); b.set_axisbelow(True); b.legend(fontsize=6.5, loc='upper center', bbox_to_anchor=(0.5, -0.2), ncol=3); b.set_title('(b)', loc='left')
    c = ax[2]; FT = pd.read_csv('tab_frontier.csv'); fh = FT[(FT.dT == 2.0) & (FT.level == 'recorded events')].sort_values('k')   # k = 1-6, reference model
    FR = pd.DataFrame(json.load(open('results_a28.json', encoding='utf-8'))['frontier']); gp = float(FR[FR.dT == 2.0].gross_peak_kW.iloc[0])
    c.plot(fh.k, fh.P_B_kW / gp, color=HU, lw=2, marker='o', ms=3.5, label='Hospital, +2 °C')
    fu = pd.DataFrame(RU['flexibility']); fu = fu[fu.g == 0.1].sort_values('k')
    c.plot(fu.k, fu.P_kW / (RU['mean_peak_gross_kW'] * 1.1), color=UNI, lw=2, marker='o', ms=3.5, label='University, +10% load')
    c.set_xlabel('PV scale factor k'); c.set_ylabel('Shaving power / mean gross peak'); c.set_ylim(0, None); c.legend(fontsize=7, loc='upper right'); c.set_title('(c)', loc='left')
    e = ax[3]                                                   # (d) open-data health-care buildings (step 19h)
    if os.path.exists('results_ext.json'):
        RX = json.load(open('results_ext.json', encoding='utf-8')); GC = {'flexibility-limited': '#c23b22', 'PV-responsive': '#2a78d6', 'unclear': '#a8a7a2'}
        seen = set()
        for bx in RX['buildings']:
            if bx['group'] == 'excluded': continue
            kk = [float(x) for x in bx['shaving_curve']]; vv = list(bx['shaving_curve'].values())
            e.plot(kk, vv, color=GC[bx['group']], lw=1.3, alpha=0.85, marker='o', ms=2.5,
                   label=None if bx['group'] in seen else {'flexibility-limited': 'Open data, flexibility-limited', 'PV-responsive': 'Open data, PV-responsive', 'unclear': 'Open data, unclear'}[bx['group']])
            seen.add(bx['group'])
        e.plot(fh.k, fh.P_B_kW / gp, color=INK, lw=2, ls='--', label='Hospital, +2 °C')
        e.set_xlim(0.9, 6.1); e.set_ylim(0, None); e.set_xlabel('PV scale factor k'); e.set_ylabel('Shaving power / mean gross peak')
        e.legend(fontsize=6.5, loc='upper center', bbox_to_anchor=(0.5, -0.17), ncol=2); e.set_title('(d)', loc='left')
    else: e.set_visible(False)
    f.savefig('fig_university.png', bbox_inches='tight', dpi=1000); plt.close(f); print('ok fig11 university')

# ---------------- Fig. S4: month-by-month evidence, orientation versus availability (step 19e) ----------------
if os.path.exists('tab_availability_monthly.csv'):
    MT = pd.read_csv('tab_availability_monthly.csv'); MT['lab'] = [pd.Timestamp(m + '-01').strftime('%b %Y') for m in MT.month]
    CASES4 = [('present', 'shared', '#c23b22', 'Present orientation, shared availability'), ('reallocated', 'shared', '#eda100', 'Re-oriented, shared availability'),
              ('present', 'independent', '#2a78d6', 'Present orientation, independent availability'), ('reallocated', 'independent', '#1b3f73', 'Re-oriented, independent availability')]
    f, ax = plt.subplots(1, 2, figsize=(10.4, 3.9), gridspec_kw={'wspace': 0.08, 'width_ratios': [2.3, 1]}, sharey=True)
    y = np.arange(len(MT)); hgt = 0.2
    for j, (o, av, col, lab) in enumerate(CASES4):
        ax[0].barh(y + (j - 1.5)*hgt, MT[f'excess_K2_{o}_{av}_kW'], hgt, color=col, label=lab)
        ax[1].scatter(MT[f'families_infeasible_{o}_{av}'] + (j - 1.5)*0.13, y, color=col, s=16, zorder=3)
    for i, r in MT.iterrows():
        if r.after_sunset:
            for a in ax: a.axhspan(i - 0.5, i + 0.5, color='#eeede9', zorder=0, lw=0)
    ax[0].set_yticks(y); ax[0].set_yticklabels([l + (' *' if s else '') for l, s in zip(MT.lab, MT.after_sunset)]); ax[0].invert_yaxis()
    ax[0].set_xlabel('Excess over the monthly cap at K = 2 (kW)'); ax[0].grid(axis='y', visible=False)
    ax[0].legend(fontsize=7, loc='upper center', bbox_to_anchor=(0.62, -0.16), ncol=2); ax[0].set_title('(a)')
    ax[1].set_xlabel('Load models with the month\nPV-infeasible (of 6)'); ax[1].set_xticks(range(7)); ax[1].set_xlim(-0.6, 6.6); ax[1].grid(axis='y', visible=False)
    ax[1].set_title('(b)')
    f.savefig('fig_availability.png', bbox_inches='tight', dpi=1000); plt.close(f); print('ok fig S4 availability')

# ---------------- Graphical abstract (replaces the two-panel version of step 20) ----------------
need = ('prof_regime.csv', 'results_a13.json', 'results_extra.json', 'tab_exact_kcrit.csv', 'results_a31.json', 'results_a32.json', 'results_a30.json')
if all(os.path.exists(x) for x in need):
    import matplotlib.patches as mpatches
    BL, AM, RD, DR, GR, BK = '#2a78d6', '#eda100', '#c23b22', '#7a1a0f', '#1baf7a', '#2b2a27'
    with plt.rc_context({'font.size': 10.5, 'axes.titlesize': 11}):
        f = plt.figure(figsize=(10.4, 6.6))
        gs = f.add_gridspec(2, 2, width_ratios=[1.15, 1], height_ratios=[1, 1], wspace=0.30, hspace=0.62)
        # (a) diurnal profile on hot working days
        a = f.add_subplot(gs[0, 0]); pr = pd.read_csv('prof_regime.csv'); p = pr[pr.reg == 'hot (>=34)']
        a.fill_between(p.hhf, p.L - p.dLh, p.L, color='#eb6834', alpha=0.22, lw=0, label='Temperature-driven load (model)')
        a.plot(p.hhf, p.L, color=BL, lw=2, label='Gross load'); a.plot(p.hhf, p.B, color=BK, lw=1.5, ls='--', label='Net import')
        a.plot(p.hhf, p.E, color=AM, lw=2, label='Rooftop PV')
        ib = p.B.values.argmax(); a.plot(p.hhf.values[ib], p.B.values[ib], 'o', color=BK, ms=5)
        a.annotate('net peak moves\nto late afternoon', xy=(p.hhf.values[ib], p.B.values[ib]), xytext=(21.0, float(p.L.max()) * 0.80),
                   fontsize=8.5, ha='center', arrowprops=dict(arrowstyle='->', color=BK, lw=0.8))
        a.set_xticks([0, 6, 12, 18, 24]); a.set_xlim(0, 24); a.set_ylim(0, float(p.L.max()) * 1.32)
        a.set_xlabel('Hour (hot working days)'); a.set_ylabel('Mean power (kW)'); a.grid(axis='x', visible=False)
        a.legend(fontsize=7.6, loc='upper left', ncol=2, columnspacing=0.8, handlelength=1.6); a.set_title('(a)')
        # (b) PV needed for energy versus peak
        b = f.add_subplot(gs[0, 1]); A13g = json.load(open('results_a13.json')); RVx = json.load(open('results_extra.json'))
        dts = [1.0, 2.0, 3.0]; ksS = [A13g['GBM, monotone (reference)'][str(d)]['k_imp'] for d in dts]
        ksP = [RVx['kstar'][str(d)]['k_peak'] if RVx['kstar'][str(d)]['k_peak'] is not None else np.nan for d in dts]
        xx = np.arange(3); top = 6.0
        b.bar(xx - 0.19, ksS, 0.36, color=GR, label='Keep annual grid import'); b.bar(xx + 0.19, [v if v == v else top for v in ksP], 0.36, color='#eb6834', label='Keep mean monthly net peak')
        for i, (u_, v_) in enumerate(zip(ksS, ksP)):
            b.text(i - 0.19, u_ + 0.12, f'{u_:.1f}', ha='center', fontsize=9); b.text(i + 0.19, (v_ if v_ == v_ else top) + 0.12, f'{v_:.1f}' if v_ == v_ else '>6', ha='center', fontsize=9)
        b.axhline(1, color=MUTED, lw=0.8, ls=':'); b.set_xticks(xx, ['+1 °C', '+2 °C', '+3 °C']); b.set_ylim(0, 7.6)
        b.set_ylabel('PV needed (× present fleet)'); b.set_xlabel('Warming (stress test)'); b.grid(axis='x', visible=False)
        b.legend(fontsize=8, loc='upper left'); b.set_title('(b)')
        # (c) monthly certificate at +2 degC: calendar of the 42 analysis months
        c = f.add_subplot(gs[1, 0]); EX = pd.read_csv('tab_exact_kcrit.csv'); EX = EX[(EX.dT == 2.0) & (EX.theta == 0.0)].set_index('month')
        BI = {x['month']: x['after_sunset'] for x in json.load(open('results_a31.json'))['binding_intervals']}
        COL = {'PV-feasible': BL, 'PV-limited': AM}; cnt = {'feas': 0, 'lim': 0, 'sun': 0, 'stop': 0}
        years = sorted({int(m[:4]) for m in EX.index})
        for m, r in EX.iterrows():
            y, mo = int(m[:4]), int(m[5:7]); row = years.index(y)
            if r.status == 'PV-infeasible':
                sun = BI.get(m, True); col = DR if sun else RD; cnt['sun' if sun else 'stop'] += 1
                c.add_patch(mpatches.Rectangle((mo - 1 + 0.05, row + 0.05), 0.9, 0.9, color=col, lw=0))
                c.text(mo - 0.5, row + 0.5, '☾' if sun else '×', ha='center', va='center', color='white', fontsize=10 if sun else 11, fontweight='bold')
            else:
                cnt['feas' if r.status == 'PV-feasible' else 'lim'] += 1
                c.add_patch(mpatches.Rectangle((mo - 1 + 0.05, row + 0.05), 0.9, 0.9, color=COL[r.status], lw=0))
        c.set_xlim(0, 12); c.set_ylim(len(years), 0); c.set_xticks(np.arange(12) + 0.5, list('JFMAMJJASOND')); c.set_yticks(np.arange(len(years)) + 0.5, years)
        c.tick_params(length=0); c.grid(False); [c.spines[s].set_visible(False) for s in ('left', 'bottom')]
        hl = [mpatches.Patch(color=BL, label=f"PV-feasible, k ≤ 6 ({cnt['feas']})"), mpatches.Patch(color=AM, label=f"PV-limited ({cnt['lim']})"),
              mpatches.Patch(color=DR, label=f"PV-infeasible: peak after sunset ☾ ({cnt['sun']})"), mpatches.Patch(color=RD, label=f"PV-infeasible: zone-wide PV stop × ({cnt['stop']})")]
        c.legend(handles=hl, fontsize=7.8, loc='upper center', bbox_to_anchor=(0.5, -0.07), ncol=2, columnspacing=0.8, handlelength=1.2)
        c.text(12, -0.12, '+2 °C, reference load model', ha='right', va='bottom', fontsize=8, color=MUTED); c.set_title('(c)')
        # (d) battery power versus energy at +2 degC and twice the present PV
        d = f.add_subplot(gs[1, 1]); BAT = {x['case']: x for x in json.load(open('results_a32.json'))['battery_K2']}
        sh, ind = BAT['present orientation, shared availability'], BAT['present orientation, independent availability']
        FB = json.load(open('results_a30.json'))['family_battery']
        (p0, p1), (e0, e1) = FB['P_UB_range'], FB['E_UB_range']
        d.add_patch(mpatches.Rectangle((e0 / 1e3, p0 / 1e3), (e1 - e0) / 1e3, (p1 - p0) / 1e3, color=RD, alpha=0.18, lw=0))
        d.axhline(sh['UB'][0] / 1e3, color=RD, lw=0.8, ls=':')
        pts = [(ind['recorded'], 'Recorded events,\nnew PV online in stops', GR, (0.50, 0.06)), (sh['recorded'], 'Recorded events', BL, (1.25, 0.42)),
               (sh['partial_d09_3h'], '90% PV loss, 3 h', AM, (1.75, 1.02)), (sh['complete_d10_3h'], 'Complete PV loss, 3 h', '#eb6834', (2.75, 1.25)),
               (sh['UB'], 'Robust over all tested dropouts\n(shaded: six load models)', RD, (3.55, 1.62))]
        for (pp, ee), lab, col, xy in pts:
            d.plot(ee / 1e3, pp / 1e3, 'o', color=col, ms=7, mec='white', mew=0.8, zorder=3)
            d.annotate(lab, (ee / 1e3, pp / 1e3), xytext=xy, textcoords='data', fontsize=7.8, color=BK,
                       arrowprops=dict(arrowstyle='-', color=MUTED, lw=0.6, shrinkA=0, shrinkB=4))
        d.text(0.12, sh['UB'][0] / 1e3 + 0.04, 'no smaller power holds every cap', fontsize=7.4, color=RD)
        d.text(6.75, 0.04, '+2 °C,\ntwice the present PV', ha='right', va='bottom', fontsize=8, color=MUTED)
        d.set_xlim(0, 6.8); d.set_ylim(0, 1.85); d.set_xlabel('Battery energy (MWh)'); d.set_ylabel('Battery power (MW)'); d.set_title('(d)')
        f.savefig('figGA.png', bbox_inches='tight', dpi=650); plt.close(f); print('ok graphical abstract')

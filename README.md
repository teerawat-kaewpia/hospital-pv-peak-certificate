# When rooftop PV cannot hold the peak: analysis code

Analysis code for the article

> T. Saengsuwan, C. Naunchan, N. Suttaduke, T. Kaewpia, *When rooftop PV cannot hold the peak: an exact
> feasibility certificate and robust flexibility requirements for hospitals under warming*, manuscript prepared
> for submission to Applied Energy (not yet published).

The repository contains the complete Python analysis, numbered in the order of the calculation, for a 2.51 MWp,
three-zone rooftop PV system at a public hospital in Chiang Rai, Thailand (3 March 2023 to 7 September 2026). With the
input data, running it reproduces every number, table and figure of the article.

**The data are not included.** The monitoring data and the utility invoices belong to the hospital, and the revenue-meter
and PV data of the second building (step 19b) belong to Chiang Rai Rajabhat University. They are available from the
corresponding author on reasonable request, together with the reference outputs of the article. `DATA_DICTIONARY.md` describes the input files and their format.

## Quick start

```
python -m pip install -r requirements.txt
# place the input files in data/ (see Data below), then
python run_all.py                 # Windows, macOS or Linux; about 35 min on a 2022 laptop
```

`bash run_all.sh` does the same on Linux or macOS. `python run_all.py RAW.csv` starts instead from the raw zone-level
portal export (Thai headers, cumulative counters). `python run_all.py --from 11` resumes at a given step. All outputs
are written to the repository root (ignored by git); the article figures are collected in `figures_for_submission/`.
`python check_reproduction.py reference_outputs . --sha256` compares a rerun with the reference outputs, which are supplied with the data on
request: every value of every JSON result file and CSV table (numbers within a tolerance, booleans and text exactly),
and it exits with code 1 if any file differs. `python test_certificate.py` runs the unit tests of the exact critical PV
scale (no data needed); `run_all.py` runs them as step 19t.

## Repository layout

| Path | Content |
|---|---|
| `01a_...py` to `27_...py` | Analysis scripts, numbered in the order of the calculation |
| `run_all.py`, `run_all.sh` | Run every step in order |
| `pea_invoices.py` | Reads the monthly invoices of the main account from `data/monthly_invoices_main_account.csv` |
| `service.py` | Zone-level energy balance used whenever PV is scaled: each zone limits its own export, so the import is the sum over zones of max(0, L_z - k E_z) |
| `pdfwrap.py` | Runs a figure script, enlarges any text below 7 pt at the printed width (at most 190 mm), and writes a vector PDF next to every PNG |
| `check_reproduction.py` | Compares a rerun with a folder of reference outputs (all JSON values and CSV tables; exit code 1 on any difference) |
| `test_certificate.py` | Unit tests of `kappa()` in step 19: hand-computed edge cases and a brute-force check on 20,000 random intervals |
| `REPRODUCTION.md` | Reproduction checklist: output files, SHA-256 checksums, tolerance, environment |
| `DATA_DICTIONARY.md` | Format of the input files |
| `requirements.txt` | Python packages |

## Data (not included; `data/` folder expected by the scripts)

| File | Content |
|---|---|
| `zone_30min_series.csv` | CT-corrected 30-min series of the three PV zones; main input (step 01b) |
| `hospital_30min_series.csv` | Hospital totals of the zone series, with the uncorrected portal import (step 12) |
| `monthly_invoices_main_account.csv` | Billing month, invoiced kWh, billed 15-min demand (kW) and invoice total (THB) of the main account |
| `university_15min_2025.csv` | University revenue-meter net import, 15-min kWh, 2025 (step 19b) |
| `university_pv_daily.csv` | Daily energy of the 10 university PV systems, 2019-2023 (step 19b) |
| `external_bdg2/` | Open data for step 19h (BDG2 meters and weather, NASA POWER), downloaded by `download_open_data.py`; public, not part of the data on request |
| `inverter_level_portal_export.csv` | Portal export of the 20 string inverters, 30-min cumulative daily energy and status (step 19f) |
| `itemised_invoices.csv` | Two itemised invoices for the tariff check (optional, step 07) |
| `tab_qc.csv` | QC summary of the raw export, copied by step 01b |

Zones are numbered as in the monitoring portal. In the as-built drawings, zone 1 (2,256.24 kWp) is labelled Zone 2 and
zone 2 (207.06 kWp) Zone 1; zone 3 (49.98 kWp) is Zone 3. The main account, billed from a single 22-33 kV revenue meter,
covers all three zones.

## Analysis steps

| Step | Script | Purpose | Article |
|---|---|---|---|
| 01a | `01a_prep_from_raw_export.py` | Raw counters to 30-min intervals, QC, closure check, invoice ratio, CT correction (/1.20) | Section 2.1 |
| 01b | `01b_load_released_data.py` | Same outputs rebuilt from the CT-corrected zone series (default start) | Section 2.1 |
| 02 | `02_core_analysis.py` | Change-point and gradient-boosting models, attribution, indicators, monthly peaks, tariff-equivalent cost, stress grid | Sections 2.2-2.4, 3.1, 3.4, 3.5; Table S4 |
| 03 | `03_uncertainty_and_tests.py` | Allocation rules, model ensemble with block bootstrap, HAC elasticity, peak-timing tests, month bootstrap | Table S4 CIs; Section 3.1 |
| 04 | `04_model_families.py` | Six model families (LOYO-CV) and forward holdout | Tables S3, S5 |
| 05 | `05_robustness.py` | Seasonal control, day types, extrapolation, cross-model stress test, Tn sensitivity, monthly table | Sections 3.5, 3.7; Table S6 |
| 06 | `06_multipliers_finegrid.py` | Fine-grid k*_SHHR and k*_peak, ensemble at +2 degC; capped SHHR at the Fig. 4 columns | Table 1; Fig. 4c |
| 07 | `07_invoices_seasons_surfaces.py` | Invoice check and Ft, uncorrected-data case, seasons and years, six-family surfaces | Section 3.3 |
| 08 | `08_multipliers_uncorrected.py` | Multipliers with the uncorrected import | Table S6 |
| 09 | `09_import_multiplier.py` (+ `raw`) | k*_imp and k*_peak for six families and the ensemble | Table 1; Tables S6, S7 |
| 10 | `10_gamma_sensitivity.py` | PV temperature-coefficient sensitivity | Table S6 |
| 11 | `11_additional_tests.py` | Measured PV scaling, persistence by year, month bootstrap of the multipliers, alternative peak definitions, proxy vs billed demand | Sections 3.1, 3.2, 3.7; Tables S2, S6, S7 |
| 12 | `12_peak_proxy_checks.py` | 41 complete months; two-interval counter misallocations; proxy vs billed 15-min demand | Sections 3.1, 3.3 |
| 13 | `13_service_level_checks.py` | Service-level import, coincident vs non-coincident billed demand, pair-mean correction of suspected counter misallocations, SHHR with on-site PV, 400 vs 600 boosting iterations | Sections 2.3, 2.4, 3.2, 3.3, 3.6; Table S6 |
| 14 | `14_feasibility_flexibility.py` | PV-only feasibility boundary and asymptotic peak floor, minimum flexibility (power, energy, duration, frequency) for the annual-average and monthly-cap targets, six families, drivers of the requirement, counter-corrected case, virtual battery with causal dispatch | Sections 2.5, 3.8, 3.9; Table 2 |
| 15 | `15_extreme_dropout_stress.py` | Design PV dropouts (depth 0.5-1.0, duration 1-4 h, worst start, highest-load working day of each month or three consecutive days): battery power and energy, months with the cap exceeded by the recorded-data battery; battery assumptions (charging power, reserve, initial state of charge, PV-surplus charging) | Sections 2.6, 3.10; Table S8 |
| 16 | `16_dropout_aware_design.py` | Dropout-aware sizing versus historical sizing over warming, PV scale, dropout depth and duration; closed-form design rule; cross-adequacy map; battery on the hospital bus or in zone 1 | Sections 2.6, 3.10; Eq. (16); Tables S8, S9 |
| 17 | `17_rule_holdout_validation.py` | Held-out validation of the screening rule: 81 parameter combinations between the fitting values, single-day and three-day events; adequacy, undersizing rate, oversizing | Section 3.10; Table 3 |
| 18 | `18_frontier_robust_sizing.py` | Monthly PV-only feasibility (critical PV scale per month, low-PV thresholds 0, 1, 5 %), robust sizing over uncertainty sets, margin calibration and independent validation, PV-battery trade-off and dimensionless ratios, grid charging of the battery | Sections 2.7, 3.8, 3.11; Tables 4, 5 |
| 19 | `19_certificate_adequacy_consensus.py` | Exact critical PV scale per month from the piecewise-linear zone balance and the PV-only infeasibility certificate (verified against the grid search of step 18); consensus of the six load-model families on PV-infeasible months; battery power-energy adequacy map at +2 degC, k = 2 and the minimum energy E_B,min(P_B) over the robust set U_B | Sections 2.7, 3.11; Table 4; Fig. 10 |
| 19b | `19b_second_site_university.py` | Transfer test at a second building: university revenue-meter net import (15-min, 2025) with its 501.84 kWp PV estimated from the hospital PV shape; measured PV scaling, exact monthly certificate under uniform load growth, flexibility and storage, 15-min sensitivity | Sections 2.8, 3.12; Fig. 11 |
| 19c | `19c_peak_accuracy_window_search.py` | Monthly peak bias and peak timing of the forward holdout; exhaustive search over the day and start of single-day PV dropouts (MW-setting vs MWh-setting events) and test of the robust U_B battery; robust U_B sizing for the six load-model families; proxy vs billed demand in the months that set the battery | Sections 2.7, 3.4, 3.11; Supplementary S8, Tables S10, S11 |
| 19d | `19d_orientation_reallocation.py` | Orientation reallocation (cases A-C): profiles of east-, south- and west-facing roof arrays, a west 30 deg array and a west facade from the measured output and GHI (Erbs, Hay-Davies, pvlib); orientation-independent certificate; smallest capacity per month and best fixed-capacity mix (linear programmes); battery for the K = 2 mixes; outage-filled sensitivity case | Sections 2.9, 3.13; Table 6; Supplementary Table S16 |
| 19e | `19e_availability_orientation.py` | Orientation versus availability of new PV: existing fleet with its measured profile, new capacity in the present or re-oriented mix, sharing or not sharing the daylight interruptions of the existing fleet (2 x 2 at K = 2 and 4); month-by-month evidence with the six load models; battery for recorded events, partial and complete dropouts and U_B | Sections 2.9, 3.13; Table 6; Supplementary S9, Table S13, Fig. S4 |
| 19f | `19f_inverter_level_checks.py` | Inverter-level checks: effective orientation of the 20 string inverters, held-out test of the irradiance-ratio profiles (late-afternoon share and bias), and the inverter records of the binding daylight interruptions | Sections 2.9, 3.13; Supplementary S9, Tables S14, S15 |
| 19g | `19g_bias_correction_curtailment_checks.py` | Upper-tail errors of the forward holdout; certificate and batteries at +2 degC with the warming increment scaled by 0.8, 1.072 and 1.2; the same with the pair-mean metering correction (caps and floors from the corrected series); daylight intervals in which export control could have limited PV output and their overlap with the cap-setting and certificate-binding intervals | Sections 2.7, 2.9, 3.3, 3.4, 3.11; Supplementary S11, Table S17 |
| 19h | `19h_external_bdg2_hospitals.py` | External test on open data: the 11 health-care buildings of Building Data Genome 2 with known coordinates and >= 85% valid hourly electricity data (2016-2017), PV simulated from NASA POWER irradiance (20% of the annual load), gradient-boosting temperature model at +2 degC; measured scaling, exact certificate, shaving power, complete 3-h PV loss; sensitivity to a +-1 h PV shift and PV shares of 10% and 30%; group rule, heating/cooling increments and separately metered utilities. Open input data are fetched by `download_open_data.py` | Sections 2.8, 3.12; Supplementary S12, Table S18 |
| 19i | `19i_certificate_lp_benchmark.py` | Benchmark of the exact certificate (Proposition 1, Corollary 1) against the month-by-month linear programmes of step 19d at +2 degC: infeasible months for the present orientation, roof and roof + west sets, exact vs LP critical scale; LP status (optimal, proven infeasible, solver failure stops the run) and constraint check of every optimal solution | Sections 2.7, 3.11; Supplementary S11 |
| 19j | `19j_certificate_counter_check.py` | PV-only certificate (exact critical PV scale, six-model consensus) for +1 to +3 degC and theta = 0, 1, 5 % with the monthly caps and load rebuilt from the pair-mean corrected import, compared with the recorded series; exact boundary of the region adequate for the design dropout (d = 0.90, D = 3 h) in the power-energy map, verified by dispatch simulation | Section 3.3; Supplementary S9, S11; Fig. 10a |
| 20 | `20_figures_main.py` | Derived metrics; Figs. 1, 2, 4, S1, S2 (Fig. 1 includes the flexibility layer); its two-panel graphical abstract is superseded by step 25 | Figs. 1, 2, 4; Figs. S1, S2 |
| 21 | `21_ipcc_and_synthesis.py` | IPCC increments and synthesis figure (extended material only) | - |
| 22 | `22_figure_robustness.py` | Robustness figure | Fig. S3 |
| 23 | `23_figure_surfaces.py` | Six-family surfaces (extended material only) | - |
| 24 | `24_figure_measured_scaling.py` | Measured PV-scaling figure and table | Fig. 3; Table S2 |
| 25 | `25_figure_feasibility_flexibility.py` | Feasibility, flexibility, dropout-stress, planning-frontier, adequacy, second-building and orientation-availability figures (Fig. 11d with the open-data buildings of step 19h), and the four-panel graphical abstract | Figs. 5-11, S4; graphical abstract |
| 26 | `26_collect_figures.py` | Copies figures under the article names | all figures |
| 27 | `27_article_tables.py` | Assembles Tables S2, S3, 1 and S6 of the article as CSV from the result files | Tables S2, S3, 1, S6 |

Steps are numbered in the order of the calculation (01-19j), followed by the figure and table steps (20-27). The result files keep their historical names (results_aNN.json, where NN is the number the step had when the file was introduced), so that the reference outputs and checksums remain comparable.

## Key assumptions

- PEA time-of-use tariff 4.2.2 (22-33 kV): on-peak 4.1839 and off-peak 2.6037 THB/kWh, demand 132.93 THB/kW/month,
  Ft 0.3972 THB/kWh (a monthly Ft inferred from the invoices is a sensitivity case); on-peak 09:00-22:00 on working days.
- CT-ratio correction of 1.20 for grid import and export in every zone (confirmed on site); PV measured by the inverters
  is not corrected.
- Neutral temperature Tn = Tb = 20.0 degC; PV temperature coefficient -0.40 %/degC (sensitivity -0.30 to -0.45);
  NOCT 45 degC; zero export in the stress test (k*_imp and k*_peak do not depend on it).
- PV scaling uses the zone-level balance (each zone curtails its own surplus); the pooled hospital-level balance is a
  sensitivity case (step 13).
- The main account is billed from a single 22-33 kV revenue meter, so the billed demand is the coincident 15-min
  maximum of the three zones.
- Installed capacity 2,513.28 kWp (4,224 modules x 595 Wp).
- Flexibility and storage (step 14): targets are the present mean monthly on-peak peak (annual-average target) and the
  present peak of each month (monthly cap); the virtual battery discharges only the excess over the cap (causal
  threshold dispatch), recharges in off-peak intervals at up to its rated power, round-trip efficiency 0.90; no costs.
  Its size is the minimum for holding that cap under these dispatch and charging assumptions, not an economic optimum.
- Dropout stress test (step 15): a deterministic envelope (worst start on the highest-load working day of every month),
  not a probability of occurrence. Step 16 calls the results scenario-based adequacy, not probabilistic reliability.
- The monthly cap applies to the 30-min on-peak proxy; the billed 15-min demand is not guaranteed.

## Reproduction

Random seeds are fixed. The reference outputs were produced by a full run from the input data on 2 November 2026,
with steps 14-17 (then numbered 23-27) added on 8-9 November 2026 and steps 18-19 (then 28-29) on 21 November 2026; steps 19b-19f on 3 December 2026, steps 19g-19i on 8 December 2026 and step 19j on 9 December 2026; full reruns on 21 and 22 November 2026 (the second after the scripts were renumbered in calculation order), on 3 and 8 December 2026 and twice on 9 December 2026 from a clean copy of the released code
reproduced every reference output (see `REPRODUCTION.md` for file names, checksums and tolerances) (Windows 11, Python 3.13, pandas 2.3, NumPy 2.3, scikit-learn 1.7,
statsmodels 0.14, SciPy 1.16, matplotlib 3.10).
Relative to the run behind the first manuscript version, zone 3 uses the as-built 49.98 kWp, the SHHR allocation uses
the PV energy consumed on site, min(E, L), and PV scaling uses the zone-level balance (`service.py`); the last change
raised k*_peak at +2 degC from 3.18 to 3.30 and k*_imp from 1.57 to 1.58.

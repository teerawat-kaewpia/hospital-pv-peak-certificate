#!/usr/bin/env bash
# Reproduces every table and figure, in the order of the calculation.
#   bash run_all.sh            start from the CT-corrected zone series (provided on request) (data/zone_30min_series.csv)
#   bash run_all.sh RAW.csv    start from the raw zone-level portal export (available from the author on request)
# Each figure script is run through pdfwrap.py so that a vector PDF is written next to every PNG.
set -e
if [ -n "$1" ]; then python 01a_prep_from_raw_export.py "$1"; else python 01b_load_released_data.py; fi
# ---- calculation ----
python 02_core_analysis.py                 # attribution, indicators, peaks, cost, stress grid, battery (~5 min)
python 03_uncertainty_and_tests.py         # ensemble + bootstrap CIs, peak tests, heatwaves (~15 min)
python 04_model_families.py                # six model families, forward holdout (~5 min)
python 05_robustness.py                    # seasonal control, day types, extrapolation, cross-model stress test
python 06_multipliers_finegrid.py          # fine-grid k*_SHHR, k*_peak and ensemble at +2 degC
python 07_invoices_seasons_surfaces.py     # invoices, Ft, uncorrected data, seasons/years, six-family surfaces (~10 min)
python 08_multipliers_uncorrected.py       # k*_SHHR, k*_peak with uncorrected import
python 09_import_multiplier.py             # k*_imp, k*_peak: six families + ensemble (~5 min)
python 09_import_multiplier.py raw         # k*_imp with uncorrected import
python 10_gamma_sensitivity.py             # PV temperature-coefficient sensitivity
python 11_additional_tests.py              # marginal capacity credit, measured PV scaling, month bootstrap, peak definitions, billed demand
python 12_peak_proxy_checks.py             # 41 complete months; counter-misallocation check of the peak proxy vs billed demand (Sections 3.1, 3.3)
python 13_service_level_checks.py         # service-level import, billed-demand aggregation, pair-mean correction, 400 vs 600 iterations
python 14_feasibility_flexibility.py      # PV-only feasibility boundary, peak floor, minimum flexibility, virtual storage (~15 min)
python 15_extreme_dropout_stress.py      # extreme PV-dropout stress test, battery assumptions (~10 min)
python 16_dropout_aware_design.py        # dropout-aware design rule vs historical sizing, adequacy map, battery placement (~20 min)
python 17_rule_holdout_validation.py      # held-out validation of the screening rule (~15 min)
python 18_frontier_robust_sizing.py      # monthly feasibility frontier, robust sizing, margin validation, PV-battery frontier (~30 min)
python test_certificate.py   # unit tests of the exact critical PV scale
python 19_certificate_adequacy_consensus.py  # exact PV-only certificate, power-energy adequacy frontier, model consensus (~20 min)
# ---- figures and scenario tables ----
python 19b_second_site_university.py   # transfer test at a second building (university, 2025; university data on request)
python 19c_peak_accuracy_window_search.py   # forward-holdout peaks, exhaustive dropout placement, load-model sensitivity of the battery
python 19d_orientation_reallocation.py   # orientation reallocation of PV (cases A-C)
python 19e_availability_orientation.py   # orientation versus availability of new PV
python 19f_inverter_level_checks.py   # inverter-level checks (data/inverter_level_portal_export.csv)
python 19g_bias_correction_curtailment_checks.py   # peak-bias, metering-correction and export-limitation checks
python download_open_data.py              # open data for step 19h (BDG2, NASA POWER)
python 19h_external_bdg2_hospitals.py      # external test on open data
python 19i_certificate_lp_benchmark.py   # certificate versus linear programming
python 19j_certificate_counter_check.py   # certificate of all six load models with the pair-mean correction; Fig. 10a boundary
python pdfwrap.py 20_figures_main.py       # Figs. 1, 2, 4, S1, S2, graphical abstract; extended figures
python pdfwrap.py 21_ipcc_and_synthesis.py # extended material: IPCC increments, synthesis figure
python pdfwrap.py 22_figure_robustness.py  # Fig. S3
python pdfwrap.py 23_figure_surfaces.py    # extended material: six-family surfaces
python pdfwrap.py 24_figure_measured_scaling.py  # Fig. 3, Table S2
python pdfwrap.py 25_figure_feasibility_flexibility.py  # Figs. 5-10
python 26_collect_figures.py               # figures_for_submission/
python 27_article_tables.py                # Tables S2, S3, 1 and S6 as CSV

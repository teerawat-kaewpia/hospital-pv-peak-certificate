"""Run the complete analysis in the order of the calculation (Windows, macOS, Linux).

    python run_all.py              start from the CT-corrected zone series (provided on request) (data/zone_30min_series.csv)
    python run_all.py RAW.csv      start from the raw zone-level portal export (available from the author on request)
    python run_all.py --from 11    resume at a given step (earlier outputs must exist)

Outputs are written to the repository root; run check_reproduction.py afterwards (see README.md).
"""
import subprocess, sys, time

FIG = 'fig'   # figure scripts are run through pdfwrap.py, which writes a vector PDF next to every PNG
STEPS = [
    ('02', '02_core_analysis.py', None, 'Models, attribution, indicators, peaks, cost, stress grid'),
    ('03', '03_uncertainty_and_tests.py', None, 'Ensemble and bootstrap CIs, peak-timing tests'),
    ('04', '04_model_families.py', None, 'Six model families, forward holdout'),
    ('05', '05_robustness.py', None, 'Seasonal control, day types, extrapolation, monthly table'),
    ('06', '06_multipliers_finegrid.py', None, 'Fine-grid k*_SHHR, k*_peak, ensemble at +2 degC'),
    ('07', '07_invoices_seasons_surfaces.py', None, 'Invoice check, Ft, uncorrected case, seasons, surfaces'),
    ('08', '08_multipliers_uncorrected.py', None, 'Multipliers with the uncorrected import'),
    ('09', '09_import_multiplier.py', None, 'k*_imp and k*_peak, six families and ensemble'),
    ('09raw', '09_import_multiplier.py', ['raw'], 'k*_imp with the uncorrected import'),
    ('10', '10_gamma_sensitivity.py', None, 'PV temperature-coefficient sensitivity'),
    ('11', '11_additional_tests.py', None, 'Measured PV scaling, month bootstrap, peak definitions'),
    ('12', '12_peak_proxy_checks.py', None, '41 complete months, counter-misallocation check'),
    ('13', '13_service_level_checks.py', None, 'Service-level import, billed-demand aggregation, pair-mean correction, iterations'),
    ('14', '14_feasibility_flexibility.py', None, 'PV-only feasibility boundary, peak floor, minimum flexibility, virtual storage'),
    ('15', '15_extreme_dropout_stress.py', None, 'Extreme PV-dropout stress test and battery assumptions'),
    ('16', '16_dropout_aware_design.py', None, 'Dropout-aware design rule, adequacy map, battery placement'),
    ('17', '17_rule_holdout_validation.py', None, 'Held-out validation of the screening rule'),
    ('18', '18_frontier_robust_sizing.py', None, 'Monthly feasibility frontier, robust sizing, margin validation, PV-battery frontier'),
    ('19t', 'test_certificate.py', None, 'Unit tests of the exact critical PV scale (no data needed)'),
    ('19', '19_certificate_adequacy_consensus.py', None, 'Exact PV-only certificate, power-energy adequacy frontier, model consensus'),
    ('19b', '19b_second_site_university.py', None, 'Transfer test at a second building (university, 2025)'),
    ('19c', '19c_peak_accuracy_window_search.py', None, 'Peak accuracy of the forward holdout, exhaustive dropout placement, load-model sensitivity of the battery'),
    ('19d', '19d_orientation_reallocation.py', None, 'Orientation reallocation of PV: certificate, minimum capacity, fixed-capacity mixes, battery'),
    ('19e', '19e_availability_orientation.py', None, 'Orientation versus availability of new PV (2 x 2), monthly evidence, battery'),
    ('19f', '19f_inverter_level_checks.py', None, 'Inverter-level checks of the orientation and availability assumptions'),
    ('19g', '19g_bias_correction_curtailment_checks.py', None, 'Sensitivity to the peak bias, the pair-mean metering correction and export limitation'),
    ('19h', '19h_external_bdg2_hospitals.py', None, 'External test on open data (BDG2 health-care buildings; run download_open_data.py first)'),
    ('19i', '19i_certificate_lp_benchmark.py', None, 'Benchmark of the exact certificate against linear programming'),
    ('19j', '19j_certificate_counter_check.py', None, 'PV-only certificate of all six load models with the pair-mean metering correction, exact design-event boundary of Fig. 10a'),
    ('20', '20_figures_main.py', FIG, 'Figs. 1, 2, 4, S1, S2 and derived metrics'),
    ('21', '21_ipcc_and_synthesis.py', FIG, 'Former supplementary: IPCC increments, synthesis figure'),
    ('22', '22_figure_robustness.py', FIG, 'Fig. S3'),
    ('23', '23_figure_surfaces.py', FIG, 'Former supplementary: six-family surfaces'),
    ('24', '24_figure_measured_scaling.py', FIG, 'Fig. 3, Table S2'),
    ('25', '25_figure_feasibility_flexibility.py', FIG, 'Figs. 5-10'),
    ('26', '26_collect_figures.py', None, 'Copy figures under the article names'),
    ('27', '27_article_tables.py', None, 'Tables S2, S3, 1 and S6 as CSV'),
]


def run(cmd, label, note):
    t0 = time.time()
    print(f'[{label}] {note}: {" ".join(cmd)}', flush=True)
    subprocess.run([sys.executable] + cmd, check=True)
    print(f'[{label}] done in {time.time() - t0:.0f} s', flush=True)


def main():
    args = sys.argv[1:]
    start = None
    if '--from' in args:
        i = args.index('--from'); start = args[i + 1]; del args[i:i + 2]
    if start is None:
        if args:
            run(['01a_prep_from_raw_export.py', args[0]], '01a', 'Raw export to 30-min intervals, QC, CT correction')
        else:
            run(['01b_load_released_data.py'], '01b', 'Load the CT-corrected zone series')
    active = start is None
    for label, script, extra, note in STEPS:
        active = active or label == start
        if not active:
            continue
        if extra == FIG:
            run(['pdfwrap.py', script], label, note)
        else:
            run([script] + (extra or []), label, note)


if __name__ == '__main__':
    main()

# Reproduction checklist

Code version: manuscript revision AE_R44 (Applied Energy submission), 9 December 2026. This version is published
as release `v1.0-AE-submission` of the repository, which is the version cited in the manuscript. The SHA-256 checksums
of the scripts below identify the code of that release and the code that produced the reference outputs.

## Levels of reproduction

| Level | Status |
|---|---|
| Internal: full rerun by the author from the CT-corrected zone series (`python run_all.py`) on a clean folder | Done on 21 November 2026, on 22 November 2026 after the scripts were renumbered in calculation order, and on 3 December 2026 from a clean copy of the released code (steps 01b-27 including 19b-19f); every JSON result file below and all 38 reference tables are byte-identical to the reference outputs. Step 19g (added 8 December 2026) was run twice, the second time in a clean copy of the run folder, with byte-identical `results_a34.json` and `tab_bias_correction.csv`. Steps 19h (extended for Fig. 11d) and 19i (8 December 2026) were each run twice with byte-identical outputs. On 8 December 2026 the complete AE_R42 code (steps 01b-27 including 19g-19i, with the open data of `download_open_data.py`) was rerun in one pass from a clean copy of the released code; all 29 JSON result files below and all 45 reference tables are byte-identical to the reference outputs. On 9 December 2026 the AE_R43 code (with the corrected `kappa()`, LP status handling, unit tests as step 19t and the rewritten `check_reproduction.py`) was again rerun in one pass from a clean copy (37 steps, about 36 min); `check_reproduction.py --sha256` passed all 74 files (29 JSON, 45 tables), all byte-identical, exit code 0. On 9 December 2026 the AE_R44 code (with step 19j) was rerun in one pass from a clean copy in a second environment (Python 3.13.13, the package versions of `requirements.txt`, open data with the checksums below): 38 steps, exit code 0; `check_reproduction.py --sha256` passed all 77 files, 64 byte-identical and 13 within a relative difference of 3.7e-12. Later on 9 December 2026, steps 06 and 20 were rerun after the changes described below: `results_a8.json` and `tab_kstar_fine.csv` stayed byte-identical, the new `tab_shhr_grid_capped.csv` was identical in two runs, and `check_reproduction.py --sha256` (corrected version) passed all 78 files, 65 byte-identical, exit code 0 |
| Independent: rerun by another person on another computer | Not yet done |
| External: rerun with data from another building | Not applicable to this study |

Figure scripts 20, 24 and 25 were changed after the 22 November 2026 rerun only in how the figures are drawn (Fig. 1 labels, including the Layer 7 text of AE_R42, gridlines, legend positions, outlined cell values in Fig. 4); no result file changed, and `results_extra.json`, which step 20 also writes, was confirmed byte-identical after redrawing.

Step 19j was added on 9 December 2026 (AE_R44). It extends the pair-mean check of step 19g from the reference model at +2 °C to all six load models, +1 to +3 °C and θ = 0, 1 and 5%, and gives the exact boundary of the design-event region of Fig. 10a. It was run with the AE_R43 step 19 (Python 3.13); its recorded-series rows reproduce `tab_exact_kcrit.csv` (all exact critical scales and classes) and `tab_model_consensus.csv` (every floor within 1e-9 kW and every class), and its corrected January 2026 cap (1,594.48 kW) equals that of step 19g. On the same day, figure scripts 20, 22, 24 and 25 were changed in presentation only: Fig. 1b (zone 1 has 17 inverters), Fig. 3a (position of the "present fleet" label), Fig. 10a (the design-event boundary is drawn from `tab_adequacy_design_frontier.csv` instead of a contour of the coarse map grid), Fig. 11c and 11d (the hospital curve is read from `tab_frontier.csv`, recorded events at +2 °C, and so extends to k = 6, with values identical to `tab_flexibility.csv` for k = 1-4), Fig. S3c (legend of the inset), Fig. S3d (full name of the linear hourly cooling-degree model) and the graphical abstract ("Keep mean monthly net peak"). The redrawn figures were made with matplotlib 3.10, and all other figures were pixel-identical to the AE_R43 files. In that environment `results_extra.json` differed from the reference file only in the last floating-point digit (relative difference below 1e-15), so the reference file was kept.

Later on 9 December 2026: (1) `check_reproduction.py` compared CSV numbers so that an infinity in the reference matched any
finite value or an infinity of the other sign in the rerun (the tolerance |x - y| <= atol + rtol |x| is infinite when
|x| is infinite). The tolerance now applies only between finite values, as it already did for JSON files. With the
corrected checker the AE_R44 rerun still passes every file, and a tamper test with 35 cases (13 with infinities or NaN in
the reference and the rerun) is detected as expected, while the previous version let three of them pass. (2) Fig. 4c was
drawn from `stress_grid.csv` of step 02, where the attributed load is not capped at the gross load, while Table 1 and
the k*_SHHR line use the capped load of step 06. Step 06 now also writes the capped SHHR at the heatmap columns
(`tab_shhr_grid_capped.csv`), and step 20 draws Fig. 4c from it, so that its k = 1 column equals Table 1. No other
result file and no other figure changed.

## Environment

Windows 11, Python 3.13.7, pandas 2.3.2, NumPy 2.3.3, scikit-learn 1.7.2, statsmodels 0.14.5, SciPy 1.16.2, pvlib 0.16.1,
matplotlib 3.10.7 (`requirements.txt`). Random seeds are fixed. The full run takes about 35 min on a 2022 laptop (Intel Core i7-12700H, 16 GB RAM).

## Commands

```
python run_all.py                                   # data/zone_30min_series.csv required (on request)
python check_reproduction.py reference_outputs . --sha256      # every JSON file and every table; exit code 1 on any difference
python test_certificate.py                                     # unit tests of the exact critical PV scale (also step 19t)
```

## Tolerance

- `check_reproduction.py` compares the full structure of every JSON result file (keys, list lengths, value types) and
  every leaf value: numbers within |x - y| <= 1e-9 + 1e-6 |x| (NaN equals NaN, infinities must match in sign),
  booleans, strings and null exactly. CSV tables are compared column by column (names, row count, numbers by the same
  rule, other columns exactly). The tolerance applies only when both values are finite, so an infinity never matches a
  finite value, NaN or an infinity of the other sign. A missing file is a failure, and the exit code is 1 if any file fails.
- On the environment above every JSON file and table is also byte-identical (SHA-256 below; `--sha256`). With other
  library versions the tolerance above is the acceptance criterion; gradient-boosting results may differ slightly
  across scikit-learn versions (use `--rtol` to report the size of such differences).
- CSV tables: identical values (SHA-256 below). Figures (PNG and PDF) are not compared by checksum, because font
  rendering and PDF metadata differ between systems; they are drawn only from the JSON and CSV files. All figure text
  is at least 7 pt at the printed width (the saved width, reduced to 190 mm when wider): `pdfwrap.py` enlarges any
  smaller text before saving, and sub- and superscripts are drawn at 0.85 of the base size so that they also reach 7 pt.

## Where the newest results come from (step 19)

| Result in the article | Output | Check |
|---|---|---|
| Exact critical PV scale and PV-only certificate (Section 2.7, Proposition 1; Section 3.11; Table 4 classes; Fig. 8a) | `tab_exact_kcrit.csv`; `results_a29.json` → `check`, `summary_exact` | 504 month cases; grid search minus exact within [0, 0.049]; class agreement 504/504; certificate equals "no finite scale" in every case |
| Six-model consensus (Section 3.11; Table 4 "All six"; Fig. 10b) | `tab_model_consensus.csv`; `results_a29.json` → `consensus` | Counts per warming level and threshold |
| Power-energy adequacy map and frontier (Section 3.11; Fig. 10a) | `tab_adequacy_PE.csv`; `results_a29.json` → `adequacy`, `P_UB_max_excess`, `E_min`, `power_below_P_UB` | Each frontier point verified by full dispatch simulation (adequate at E_B,min, inadequate at 0.995 E_B,min); power just below P_UB inadequate even with 20 MWh |
| Certificate with the pair-mean metering correction for all six load models (Section 3.3; Supplementary S9, S11) | `tab_certificate_pairmean.csv`; `results_a36.json` → `summary`, `cap_changes` | The recorded-series rows reproduce `tab_exact_kcrit.csv` and `tab_model_consensus.csv` |
| Design-event boundary in Fig. 10a | `tab_adequacy_design_frontier.csv`; `results_a36.json` → `design_power_kW`, `design_frontier` | Each point verified by dispatch simulation (adequate at E_B,min, inadequate at 0.995 E_B,min) |
| Fig. 10 | drawn by step 25 from the files above | - |

Run times of the exact solver and the grid search are printed by step 19 but not stored, so that `results_a29.json`
is byte-identical between runs (checked with two consecutive runs on 22 November 2026).

## Open input data of step 19h (downloaded 8 December 2026)

| File | SHA-256 |
|---|---|
| `external_bdg2/metadata.csv` | `992d0b29f24f96ad4332bc4dbb534b7bdd7dd2689aad093f94e93068ecddca02` |
| `external_bdg2/electricity_cleaned.csv` | `b6ffc9b4dfcefe5c753594730a08ae822b0d50fec6815abb8f185591e6c630a3` |
| `external_bdg2/weather.csv` | `a8189f1c6acdf3b9933a9e6354b8e7c1278cd56a7075929623a17565d44f04bd` |
| `external_bdg2/nasa_power/Rat.csv` | `adacbd44c6e86d57e6f919da1782adcb3b3eb56278d5935f7814f561822d1f1d` |
| `external_bdg2/nasa_power/Hog.csv` | `c784e65a7a2871b115fb3c9af957ff41cfb7fc1fa4faef193684af96c8069316` |
| `external_bdg2/nasa_power/Mouse.csv` | `7b15d3cb68e0f07a1ef0984d9d3b23d195f7c2e7faf071269502b925ae8bc116` |
| `external_bdg2/nasa_power/Fox.csv` | `86c31c3dd59ca301d85cdb57f590763adef59c48ce216e15d2d95016bf13a3c5` |

## Result files (reference outputs; supplied with the data on request)

| File (historical name) | Step | Used in | SHA-256 |
|---|---|---|---|
| `results.json` | 02 | Sections 2.2-2.4, 3.1, 3.4, 3.5; Table S4 | `0242490620a347af42dfba6094386638e96d4e4faa8556def1f5548595980b50` |
| `results_a7.json` | 06/07 | Table 1; Section 3.3 | `1cd1cabed215e954fdc704b956206c6852b6a6efe58db86069f11df6e7b41cd6` |
| `results_a8.json` | 08 | Table S6 | `fe8d21dfe52823fe00b85fd959774f3b279c9ed0dcc0156f3f6128cdd0bbd1e0` |
| `results_a10.json` | 09 | Table 1; Tables S6, S7 | `917ea0aaee69fe7595893995a4a13fcdaa4251d4bb2ce55afcf1e166aab78428` |
| `results_a12.json` | 09 raw | Table S6 | `b906d081395043c37a01cf4d7ce6608e7b69b0f98de8806ee1bd8996f7c90f32` |
| `results_a13.json` | 11 | Sections 3.1, 3.2, 3.7; Tables S2, S6, S7 | `54f871309ab2ee9f1eb8e76f24dcac9a2799b81bc241a8d22a786cf8a14cc501` |
| `results_a17.json` | 24 | Fig. 3; Table S2 | `315f9123f6302bec48063c94f5eb886dc5e79991209233e6e7949b6413c0f5af` |
| `results_a20.json` | 12 | Sections 3.1, 3.3 | `3b22567ce833c57fd1272d43d0128757d5a83a486fe253ae6f4fd214532ea3fb` |
| `results_a21.json` | 13 | Sections 2.3, 2.4, 3.2, 3.3, 3.6; Table S6 | `43fb02d3197e8deb877040e644624ae32a6ae94b73b60381d572144aec7aadc5` |
| `results_a23.json` | 14 | Sections 2.5, 3.8, 3.9; Table 2 | `fb4127edc766927a7eeaf520c468e84675f5b471c6463893e898c8c91f79e45c` |
| `results_a25.json` | 15 | Sections 2.6, 3.10; Table S8 | `3e024f9ecfc9df84ae8181c76b4750d3f11322196e22ae0f2cac76020cf1ac60` |
| `results_a26.json` | 16 | Section 3.10; Eq. (16); Tables S8, S9 | `a5ddd702d5d3a274d95655d84b610c21a64fb5eee105b3fcb853cc0033b4bfef` |
| `results_a27.json` | 17 | Section 3.10; Table 3 | `fc3ac7a499c62d334c6ab23d894e5dcbc65cb0d4269c7622485e85ac1033c08c` |
| `results_a28.json` | 18 | Sections 2.7, 3.8, 3.11; Tables 4, 5 | `ed6b858b6040f5bd1b0a7cbf8187987ff82d7222f578408e68245e856e3bcc00` |
| `results_a29.json` | 19 | Sections 2.7, 3.11; Table 4; Fig. 10 | `efc6c863f5f7b177249478ce21474d81f551d1b2278c93e3851c46986fe7b267` |
| `results_uni.json` | 19b | Sections 2.8, 3.12; Fig. 11 | `2f2a28ba7e119ed9ad956ee60e315e689b108f919a91d62de0c9aa8ab437ca40` |
| `results_a30.json` | 19c | Sections 3.4, 3.11; Supplementary S8, Tables S10, S11 | `cbefdf3025fc35954ce0dc107ac73d5c4098a7a76541c09b08662c6b6b22d6ac` |
| `results_a31.json` | 19d | Sections 2.9, 3.13; Table 6; Supplementary Table S16 | `7ad298eabb13135a2427adcaa4876c3aa41a338d515cb29c6a908899e446aa44` |
| `results_a32.json` | 19e | Sections 2.9, 3.13; Table 6; Table S13, Fig. S4 | `fbd0bdce1d8c1c70bff233f375d53ba6f4bf6fad11714d9c7d5c2f1bba37ae46` |
| `results_a33.json` | 19f | Sections 2.9, 3.13; Tables S14, S15 | `78078e702ee0ca99c4529cba3ae4c8f4dde423ef87218c9e66840a09fa108c53` |
| `results_a34.json` | 19g | Sections 2.7, 3.3, 3.4, 3.11; Supplementary S11, Table S17 | `7a1cf2f175abea6aef5e62bd35ec96a1ccdfdc3742756dd0bbfcfd1534c23263` |
| `results_ext.json` | 19h | Sections 2.8, 3.12; Fig. 11d; Supplementary S12, Table S18 | `bf8f6c7309054eebc4800de35d8b1702e3ed29cf53a79fc83605739f454ea393` |
| `results_a36.json` | 19j | Section 3.3; Supplementary S9, S11; Fig. 10a | `21f349b42e8644cb5ca7303b72a2cfa34fbec42b42870bb4f6f70f582790767d` |
| `results_a35.json` | 19i | Sections 2.7, 3.11; Supplementary S11 | `42e44d79c0681008c62b2a669ea9694fa33ca698b9c0d5cac96d132961104795` |
| `results_rev.json` | 03 | Table S4 CIs; Section 3.1 | `5df0fb790afc521770982fcc0b43625b60fc9bb80a0ef204b651f109e830c09a` |
| `results_val.json` | 05 | Sections 3.5, 3.7; Table S6 | `793d6c5a6a04958820662b644e58b12b376d3197421f242d03b4a184f413185d` |
| `results_ipcc.json` | 21 | former supplementary material | `18823145eb57fd871b4839f1136a8f3a4cf5157caf9b9dadd7db7fc7b7248ee5` |
| `results_extra.json` | 04 | Tables S3, S5 | `d094f27bf5fab043ee8b214a658cead9c3bad97e69c48dae655ea4572e11a3c9` |
| `results_a13_raw.json` | 11 | Table S6 | `c189e2110b2d52996462b65872bcbfdf4cd4363cc768b4e5aba8ce0b08cbcd2c` |
| `results_a13_gamma.json` | 10 | Table S6 | `3a9b2f92e1eef46f93ac70fca606a35c7296873ec1fa1f390cfce2af457f9703` |

## Tables (reference_outputs/tables)

| File | SHA-256 | Identical in the 22 Nov 2026 rerun |
|---|---|---|
| `peaks_monthly.csv` | `a539a2459b0a8d3fc085c5a3796facb09d6cccbba029dd77e795cef0686fca2c` | yes |
| `peaks_monthly_checks.csv` | `b1a91c7870c25286d19373cc53ace79233182b935d094c8c935c609dfc6318ed` | yes |
| `tab_adequacy_PE.csv` | `300fec5315b90ea4af0519ec079494cf6763ff9fe8fcca7323a1261db8764854` | yes |
| `tab_adequacy_design_frontier.csv` | `9727ee288dcc67265689f01d7b6322fa47dbaaaf9018f345df9d862174deff8d` | new in step 19j (9 Dec 2026) |
| `tab_adequacy_map.csv` | `b836d67e85332fc7489ee9691bdebe0c07d29751df139dca86b28c5b4e12ee13` | yes |
| `tab_availability_2x2.csv` | `3ceddef646d117f92c07b950491be546206d326e1d162bbaadec31f626525421` | added with steps 19b-19f, byte-identical in the AE_R43 rerun of 9 Dec 2026 |
| `tab_availability_monthly.csv` | `1b89ee675362b548e985ea2ac33692252d5db3ce4dc370a6cdc76b35c7078017` | added with steps 19b-19f, byte-identical in the AE_R43 rerun of 9 Dec 2026 |
| `tab_battery_variants.csv` | `d0b26db0226b8fcfc6a18f5d73126b5859853494eedef71b9b5753e3972c8dc6` | yes |
| `tab_bess.csv` | `bbce2e20b2e5683211b9b2c671ea4361c3f46cdd17f730e97b63de65764805c0` | yes |
| `tab_bias_correction.csv` | `86650e7e6eec7a6acb46dd95c39d9d2a3427629c10bf2bbeddf528063b0f5f4a` | added 8 Dec 2026 (step 19g, rerun identical) |
| `tab_bill_reconciliation.csv` | `8a9b727432dcd374f0cb1ddbd10daa9b67831b90c6244f73b8e72708ee8acbc1` | yes |
| `tab_design_rule.csv` | `ad018ccc44812681ccc9eec52f18406d165205f77f5bdda5fc02b30e65cf2a61` | yes |
| `tab_certificate_pairmean.csv` | `29611854d67035f9179d06e4263be000504b5845f37c4157e5fb6cc53aeba5a9` | new in step 19j (9 Dec 2026) |
| `tab_dropout_stress.csv` | `8da287b3a45bf1340476a3ceb4f7f17ae557f2a5e6498086c60cf7c95391a017` | yes |
| `tab_exact_kcrit.csv` | `439f5991dbe738b96629b3842583a1abe80dbe6ae408840c5f695c6c6e3434ac` | yes |
| `tab_ext_bdg2.csv` | `14db0d75c570af9fb8dd1a9142311db80fe37c6099d4abef8eb895ea90324ad9` | added 8 Dec 2026 (step 19h, rerun identical) |
| `tab_ext_bdg2_monthly.csv` | `40c81c0a05d64aac7b4addbbe8b820effc6c764148d60403c4d842af7de23a2d` | added 8 Dec 2026 (step 19h, rerun identical) |
| `tab_family_battery.csv` | `f3c810918ea287eee511251f9401c589fdad8add187af8d657ad27c1444158f3` | added with steps 19b-19f, byte-identical in the AE_R43 rerun of 9 Dec 2026 |
| `tab_feasibility.csv` | `9d5b1e7b26b16110c23fc1a3df87153eb67efdbf8f09250f2375c6168eb326c2` | yes |
| `tab_flexibility.csv` | `ed6778978c96ff03b39dd7d83ba71096a7f20c2a3fc93c5bdd6a0009fd96873a` | yes |
| `tab_frontier.csv` | `e7e8857d2cf94c9707eab71eff11f70037998f735778c9a97bb7146e1e7abdfc` | yes |
| `tab_hist_vs_aware.csv` | `1e4d9087afdb662a4797ada2f3a9d0b88065d65f5cb623fdfaf7691ab2e08799` | yes |
| `tab_holdout_peaks.csv` | `3a6cdbe281b3a71ba42458f01d8c529708867417c2c3ffaaf733196fd5dfb1e7` | added with steps 19b-19f, byte-identical in the AE_R43 rerun of 9 Dec 2026 |
| `tab_inverter_interruptions.csv` | `1c36a8eb75f06aa6a06ce55437a4b1a33324bb6528600538afb2970d11f2a711` | added with steps 19b-19f, byte-identical in the AE_R43 rerun of 9 Dec 2026 |
| `tab_inverter_orientation.csv` | `3cb1ef5822c5806cf1a2fc2ddf3fbc38e6df5b504849a575fb42c8cd72772888` | added with steps 19b-19f, byte-identical in the AE_R43 rerun of 9 Dec 2026 |
| `tab_invoice_ratio.csv` | `ec10f61871c5c81dc0619d8bfe1b73e17050266c62b80ada4803ce95ab442c78` | yes |
| `tab_kstar_fine.csv` | `3d5c03fad3bb618ee160eb703f73cc0f0f723ac07cae78285c5e62faadbc540d` | yes |
| `tab_margin_validation.csv` | `75d479f86c8f36b618559813f7738a11cc04da8f31ff505f5cf024bbf2519967` | yes |
| `tab_measured_scaling.csv` | `902a8c5150d99910114be06e253ff66869f7005ef8fef930f8f9a31414031683` | yes |
| `tab_measured_scaling_fine.csv` | `01f85cd457f417c4982c257fea66ae684f1bc80da9725b13a43657d08e589589` | yes |
| `tab_metric_season_year.csv` | `e6f738684e8f69db81eb5ea7e416ebbc8852c25f92f392a7c21c35ef135f17f1` | yes |
| `tab_model_consensus.csv` | `285d47894eb361c46bf704efd7020bc03d3be391e765a37ce953cb8a9c3e6ab3` | yes |
| `tab_model_sensitivity.csv` | `fa2347c2910194527da024e94ab978464d39bb8614452ab7be986a95a9ee3779` | yes |
| `tab_monthly_billing.csv` | `a2c76913015fcabfd5427211e8416b814cbc8ff0b517a61a15f91d984c870491` | yes |
| `tab_monthly_feasibility.csv` | `170ac1d9ad88cfcbe83eb3e13a589d0f2059103c3ce5c80a886f24b2d9522c97` | yes |
| `tab_orientation_fixedK.csv` | `0e2e2cb657b5e531728ddf6726858ec4661b4457a2c26f4f87beb0fe5a9c2b6f` | added with steps 19b-19f, byte-identical in the AE_R43 rerun of 9 Dec 2026 |
| `tab_orientation_monthly.csv` | `3f81bf03a202a8f91ff18004879b686b2e6a0ea2e3b6d042e2f14b0861f4c62b` | added with steps 19b-19f, byte-identical in the AE_R43 rerun of 9 Dec 2026 |
| `tab_placement.csv` | `d48186f2dfc85cbdfa9c7af04bb85b48451cd53294a1cc0ad6d0e5c30f43e87f` | yes |
| `tab_robust_sizing.csv` | `58a5490ec7e2eb5f8d4dd371b37f3ef014ba229e96f52c1ce38e0a9153cdc087` | yes |
| `tab_rule_holdout.csv` | `dd541af7b22aec5a560f821442a0369f78a22d6ec23701664970d983a120cfde` | yes |
| `tab_shhr_grid_capped.csv` | `09c9a61eb44f13cfce280c7dd7c10193933b7efc09bdbbe5b0193859d33f7894` | new in step 06 (9 Dec 2026, Fig. 4c), rerun identical |
| `tab_uni_monthly.csv` | `70d7f96cf1afe4be11dda0d3e050658c1e48160c86d3cb75f75784b9afa86c46` | added with steps 19b-19f, byte-identical in the AE_R43 rerun of 9 Dec 2026 |
| `tab_uni_scaling.csv` | `d27b3701ce01f4a795652f5623ab640319825a287b4971702e2dfab2cf767a71` | added with steps 19b-19f, byte-identical in the AE_R43 rerun of 9 Dec 2026 |
| `tab_window_search.csv` | `3bb58fb7be9c767e85f58b548e191939d35c529e133f65f8b4a58846e76a1569` | added with steps 19b-19f, byte-identical in the AE_R43 rerun of 9 Dec 2026 |
| `table2_measured_scaling.csv` | `bfe33a48c04666cf68679dadf56d108a8acdf25bd6329488928a367fd9b42248` | yes |
| `table3_model_skill.csv` | `1263f815fff39feb10e94b03fe08c72fd5c27f5ec90c5f06d0d6f7a73cc5dacd` | yes |
| `table6_multipliers.csv` | `db136db751edf2eed48feae98de20770b32ab727e7ba68af432bf09e76e0e1e7` | yes |
| `table7_uncertainty.csv` | `a5f882059533509a39046c378c9ae7620a0a5558e9d412eefe55b543e375daa1` | yes |

## Scripts (code version)

| Script | SHA-256 |
|---|---|
| `01a_prep_from_raw_export.py` | `5b956b5fad05da0145b838f8cc0ded6e7d29f666058e6cd575c84bcc410441ca` |
| `01b_load_released_data.py` | `2101c2965239dd1f2e20d0dbf91a09e5905b8ca64277a86e999dacabefe5f91f` |
| `02_core_analysis.py` | `fc3a09541b23e3e456938d9aa2ea4823e730558dad24cb1948f1923a0604344d` |
| `03_uncertainty_and_tests.py` | `e28f41413776bb317edd9261b6dd4ceb2bb63ac9b2fa9b7fa23ce160462e1fee` |
| `04_model_families.py` | `810f129806677088f2eb35aab0283efb39252df00384a8b10243992fe862f24a` |
| `05_robustness.py` | `707100201fedf9a5528b4e95476a40dab310b99feb1c9c4327482ed122e40895` |
| `06_multipliers_finegrid.py` | `82a4d7486a68d782284849d619e483363b9df7a224750065024ae388feb30f92` |
| `07_invoices_seasons_surfaces.py` | `39dd16c1b14860bf2013327415217f20fdb95c975ef507f5ac1f6076acc13c33` |
| `08_multipliers_uncorrected.py` | `49654252df710f380671a7aab1e0577266828bdc3e547686b94673ee863f6690` |
| `09_import_multiplier.py` | `c6e06b5021ff852b5ee9701c4ef5e9930514a52e4ad7eb5136477d38960a930e` |
| `10_gamma_sensitivity.py` | `78e60b0a2587f827bad813bed5ac90dc7cd54481149c52f0cfd92e2499284505` |
| `11_additional_tests.py` | `9da35dc8dc572cc4e5b7bbb78cb40611086e8bad24d2cc81ef8a69a5b81900f7` |
| `12_peak_proxy_checks.py` | `39bad81c72532c143a4aea74d1f78fe80303e32e9fafa1fc1c750d5b97c068c7` |
| `13_service_level_checks.py` | `096790c297b66c0ab3e46a960931b8330babfd2b84e6eef810ebc61e98897b35` |
| `14_feasibility_flexibility.py` | `65ec82fcb00ed3ebe46fddecc31615fb798d793af6acea1e45f65b009d91edd6` |
| `15_extreme_dropout_stress.py` | `13d6aa3a7ab9b14d96d88e30337172f1d348e723899d127be8fcbf8bdc0a7c4c` |
| `16_dropout_aware_design.py` | `22164b4f75bd4d3122bff7a4cad60129bf44eab0523ebf97d4a570de914833b6` |
| `17_rule_holdout_validation.py` | `9a526a4ba5fe3702b66235e3218f85ce1fb22c9a73feb35d3096c4c201a10e02` |
| `18_frontier_robust_sizing.py` | `57ab82e50e2ae0564d04ed01e79e19dd725f45cd09bc720df20afde5689015b5` |
| `19_certificate_adequacy_consensus.py` | `11607eeafeede400b5f407ec800c3a5c49fbe74030a54ea163ac65741b2958b4` |
| `19b_second_site_university.py` | `d01484088e233054a52361f1357d92798bc41a2089588b1824f32c51a538482b` |
| `19c_peak_accuracy_window_search.py` | `ed420362727db63eb5817a6102eb7654cd012c4db6a65137dab37b78f2f61c90` |
| `19d_orientation_reallocation.py` | `bc570ad89e9e1bbcaf19088834082c9a2ce86339aafa9cf9ba771e9bc3136b65` |
| `19e_availability_orientation.py` | `4322d53378ecf6a488155605c3014a52a78fccd97046734de687e61f17d51d8f` |
| `19f_inverter_level_checks.py` | `0829152fb52f48a1cbbc3e3c2f112b29fe2ee4c092e78171e25c881564019c9f` |
| `19g_bias_correction_curtailment_checks.py` | `a79404896821427c467e414dd062b8a4eee67c774fbb3f2b7caebfed0e318e97` |
| `19h_external_bdg2_hospitals.py` | `a3bddfd8cb8cef22f51baadee67e2a4b90733ed05363928033a1e82395c60875` |
| `19i_certificate_lp_benchmark.py` | `45da0d33298e115363253f963b1cb935ccedb546ac17533c45bda9b95ca4ec6b` |
| `19j_certificate_counter_check.py` | `cd00233d0f6a39379322aa85034926d7e27dd4615020ea6da032f2ac6f41910d` |
| `20_figures_main.py` | `9043c4fae668421fbc22e24b2a982caf48a4e2ffb66aad91d03e23671e6c2855` |
| `21_ipcc_and_synthesis.py` | `72c285b8230b8a93d1f2e3c818c9b834585551521255deaec463ffa2e533b47a` |
| `22_figure_robustness.py` | `a30de15e0292a3054b506071a137f52c88573d6211761fe464193c076adeb4b2` |
| `23_figure_surfaces.py` | `b4682d857b4d66947d66c66c0d5b5de5f5d9097e6433e767e237783919ad3d9b` |
| `24_figure_measured_scaling.py` | `9a429e69826af5d03b2507383aa45a1f73b0cc647362fa0edb929e4b66ce9047` |
| `25_figure_feasibility_flexibility.py` | `88b7feb04dc52d608bf3fb56e643f29f11272511a8dd389856abf92ad2b7521f` |
| `26_collect_figures.py` | `3b281b9b2eaa930382af4d919360d7d73d12382aec9fddf6b6bfb8a6386262f9` |
| `27_article_tables.py` | `15a05ec3db9c803226698c83520c69f77d753f940e485ced0a1f263d9b1b0743` |
| `check_reproduction.py` | `dd21e19c6564de30f8e32a7bf0cab9e9866ab3515ed9853285f5ba3685551134` |
| `test_certificate.py` | `0fb8a3e36a04a291ce753bf8a11e9043bab139aaef5b58127a33c9be021df472` |
| `download_open_data.py` | `5bd909f9b4d535493a27a3cdb34bb0ecf40d211367ededdf864960a0eff5da38` |
| `pdfwrap.py` | `2d6be37182fab6b8af0c6489fb49c0a718e27056acdf409d6ad8d6f55a8762b4` |
| `pea_invoices.py` | `66eb83f8921cace703af9e639b60808f57f73c928e29eb4230903734f6e3ea4d` |
| `run_all.py` | `626a898f9c4a68a9cd5079e61c4ecaf04a698511668d66f0c2b25813a713faf6` |
| `service.py` | `7efe0f6a8ddd04ca8a3403f03685428a22296b8dc1164a6a0eb4ba17385a1520` |

# Data dictionary (input files, not included in the repository)

The data belong to the hospital and are not published with the code. They are available from the author on reasonable
request; place the files in a folder `data/` in the repository root before running
the analysis. This dictionary describes the format the scripts expect.

The two 30-min files are CT-corrected (grid import and export divided by 1.20), sorted by time (and zone) on a complete 30-min grid
from 2023-03-03 00:00 to 2026-09-07 23:30 local time (UTC+7). Missing values are empty. Timestamps mark the end of the interval.

## data/zone_30min_series.csv (185,040 rows = 61,680 intervals x 3 zones)
| Column | Description | Unit | Notes |
|---|---|---|---|
| interval_end_local_time | End of the 30-min interval | YYYY-MM-DD hh:mm | |
| zone | Zone number, as in the monitoring portal | - | 1, 2, 3 (as-built drawings: zone 1 = Zone 2, zone 2 = Zone 1, zone 3 = Zone 3) |
| zone_kWp | Installed PV capacity of the zone (595 Wp x number of modules, as-built string layout) | kWp | 2256.24 (3,792 modules), 207.06 (348), 49.98 (84); total 2513.28 |
| pv_kWh | PV energy, E | kWh | Difference of lifetime counters; empty if rejected by QC |
| gross_load_kWh | Gross load, L = E + B - X | kWh | From corrected B and X |
| grid_import_kWh | Grid import, B | kWh | Portal value / 1.20 |
| export_kWh | Export, X | kWh | Portal value / 1.20 |
| ghi_W_m2 | Global horizontal irradiance of the zone sensor | W/m2 | Night-time gaps set to 0 |
| ambient_temp_C | Ambient temperature of the zone sensor | degC | |
| pv_power_kW | Instantaneous PV power reported by the portal | kW | |
| plant_status | Portal status | - | normal, alarm, fault |

## data/hospital_30min_series.csv (61,680 rows)
| Column | Description | Unit | Notes |
|---|---|---|---|
| interval_end_local_time | End of the 30-min interval | YYYY-MM-DD hh:mm | |
| pv_kWh, gross_load_kWh, grid_import_kWh, export_kWh | Hospital totals of the zone values | kWh | Only when all three zones passed QC; export = 0.10% of PV |
| grid_import_portal_raw_kWh | Grid import as recorded by the portal | kWh | Uncorrected (sensitivity case, invoice check) |
| ambient_temp_C, ghi_W_m2 | Median of the three zone sensors | degC, W/m2 | |
| non_working_day | Weekend or Thai public holiday | 0/1 | holidays library |

The 60 intervals missing in all three zones (2024-05-31 and 2024-08-07) are empty rows.

## data/monthly_invoices_main_account.csv (45 rows, January 2023 to September 2026)
| Column | Description | Unit |
|---|---|---|
| billing_month | Billing month (meter read at month end) | YYYY-MM |
| invoiced_energy_kWh | Billed energy of the main account | kWh |
| billed_demand_kW | Billed 15-min on-peak demand | kW |
| invoice_total_THB | Invoice total incl. Ft and 7% VAT | THB |

Account identifiers are omitted. The main account, billed from a single 22-33 kV revenue meter, covers all three zones.

## data/itemised_invoices.csv (2 rows; optional, used only for the tariff check of step 07)
| Column | Description | Unit |
|---|---|---|
| month | Billing month of an itemised invoice | YYYY-MM |
| on_peak_kWh, off_peak_kWh | Billed on-peak and off-peak energy | kWh |
| billed_demand_kW | Billed 15-min on-peak demand | kW |
| base_amount_THB | Invoiced base amount (energy, demand and service charges, before Ft and VAT) | THB |

## data/inverter_level_portal_export.csv (1,235,520 rows = 61,776 records x 20 inverters; used only by step 19f)
Portal export of the 20 string inverters (17 in zone 1, 2 in zone 2, 1 in zone 3), 3 March 2023 to 7 September 2026.
| Column | Description | Unit |
|---|---|---|
| source_file | Daily portal report the row was read from | - |
| zone | Portal zone name (Zone1, Zone2, Zone3) | - |
| datetime | Time stamp, local time (UTC+7), end of the 30-min interval | YYYY-MM-DD HH:MM |
| inverter_name | Portal inverter name. In zone 1, names were re-assigned to other machines on 13 June 2023 14:30; step 19f relabels earlier rows (old -> later name: 09-17, 16-16, 02-02, 12-15, 15-13, 01-07, 10-01, 14-11, 17-14, 03-09, 05-12, 08-06, 06-04, 07-10, 04-05, 13-08, 11-03) | - |
| serial_number | Inverter serial number | - |
| equipment_status | Status reported by the portal (Thai; "ปกติ" = normal) | - |
| actual_daily_production_kwh | Cumulative daily AC energy of the inverter; differenced to 30-min energy | kWh |
| lifetime_production_kwh, theoretical_daily_production_kwh, pct_of_theoretical | Portal counters, not used | kWh, % |

## data/tab_qc.csv
Quality-control summary of the raw export per zone: raw records, duplicated time stamps, expected intervals,
missing counter values, intervals rejected by QC (including missing values), valid share (%) and the energy-balance
closure residual (median, 99th percentile, kWh).

## Revision note
The portal configuration lists zone 3 as 49.90 kWp; the as-built string layout (84 x 595 Wp) gives 49.98 kWp, which is
used here and in the article.

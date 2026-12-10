"""Monthly PEA invoices of the hospital main account (TOU 4.2.2, 22-33 kV).

The invoice data are not part of the repository. They are read from data/monthly_invoices_main_account.csv, which is
available from the author on reasonable request, subject to the hospital's approval (see README, Data).
INVOICES: list of (month, kWh, kW, THB) = billing month (meter read at month end), billed energy, billed 15-min on-peak
demand and invoice total including Ft and 7% VAT. Account identifiers are not used."""
import csv, os

PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'monthly_invoices_main_account.csv')
if not os.path.exists(PATH):
    raise FileNotFoundError(f'{PATH} not found: the invoice data are not included in the repository; see README (Data).')
with open(PATH, newline='', encoding='utf-8') as f:
    INVOICES = [(r['billing_month'], float(r['invoiced_energy_kWh']), float(r['billed_demand_kW']), float(r['invoice_total_THB']))
                for r in csv.DictReader(f)]

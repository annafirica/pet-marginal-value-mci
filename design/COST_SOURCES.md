# Cost sources

Every number used in `config/costs.yaml`, where it came from, and what remains unverified.
Accessed October 3, 2026.

## Payment rates (CY2026 Medicare hospital outpatient, national unadjusted)

Source read: SNMMI, *Reimbursement Hospital Educational Material: Medicare HOPPS (APC) 2026 Final vs
Oct 2025*, revised November 24, 2025.
https://snmmi.org/common/Uploaded%20files/Advocacy/SNMMI_HOPPSOct2025vs2026FR_11.24.2025%206509524791.pdf

Rows as printed (columns: code, APC Oct 2025, APC 2026, status Oct 2025, status 2026, payment
Oct 2025, payment 2026, % change):

| Code | Row as printed | Used as |
| --- | --- | --- |
| 78608 | `78608 5594 5594 S S $1,458.59 $1,460.92 0.2%` | FDG brain PET, $1,460.92 |
| 78814 | `78814 5594 5594 S S $1,458.59 $1,460.92 0.2%` | amyloid PET/CT procedure, $1,460.92 |
| 78811 | `78811 5593 5593 S S $1,305.48 $1,322.69 1.3%` | not used (PET without CT) |
| A9552 | `A9552 N N Packaged into APC rate Packaged into APC rate` | FDG tracer, $0 separately |
| A9586 | `A9586 1664 1664 K K $2,194.62 $1,825.64 -16.8%` | florbetapir, $1,825.64 |
| Q9982 | `Q9982 9459 9459 K K $1,866.58 $1,944.01 4.1%` | flutemetamol, $1,944.01 |
| Q9983 | `Q9983 9458 9458 K K $1,273.76 $1,584.67 24.4%` | florbetaben, $1,584.67 |

**Not verified against CMS directly.** The CMS OPPS Addendum B files could not be opened from the
analysis environment. Before citing, check these rows in Addendum B (January or July 2026):
https://www.cms.gov/medicare/payment/prospective-payment-systems/hospital-outpatient-pps/quarterly-addenda-updates
Tracer payment rates can change between quarters.

## Billing codes for amyloid PET

CMS Transmittal R12364CP, Change Request 13429, November 16, 2023: amyloid PET is billed with
"A PET HCPCS code (78811 or 78814)" and "Aβ HCPCS code A9586 or Q9982 or Q9983".
https://hhs.gov/guidance/sites/default/files/hhs-guidance-documents/R12364CP.pdf

## Why tracers are added separately

From CY2025, CMS pays separately for diagnostic radiopharmaceuticals whose per-day cost exceeds a
threshold ($630 in CY2025, $655 in CY2026), and packages cheaper ones. This is consistent with the
status indicators above (amyloid agents K = separately paid; FDG N = packaged). Reported by SNMMI,
Sidley Austin and the American College of Radiology summaries of the CY2026 final rule; the Federal
Register text itself was not read.

## Which tracer is the base case

In the amyloid analysis sample, 500 of 599 scans used florbetapir (FBP), 97 florbetaben (FBB) and
2 another tracer code (from `TRACER` in `UCBERKELEY_AMY_6MM`). The base case is florbetapir; the
low and high cases are the cheapest (florbetaben) and most expensive (flutemetamol) agents.

## Coverage, as distinct from price

Payment rates say what Medicare pays when a scan is covered, not whether this use is covered.
- **Amyloid PET:** covered nationally under the 2023 change cited above.
- **FDG PET:** NCD 220.6.13 ("FDG PET for Dementia and Neurodegenerative Diseases", as displayed on
  the CMS coverage database on October 3, 2026) covers it for the differential diagnosis of
  frontotemporal dementia versus Alzheimer's disease under specific requirements. For mild cognitive
  impairment and other uses it is covered only "in the context of an approved clinical trial".
  https://www.cms.gov/medicare-coverage-database/view/ncd.aspx?NCDId=288

The FDG price is therefore a reference price for a prognostic use that Medicare does not routinely
cover.

## Not included, and why

| Component | Status |
| --- | --- |
| Physician professional fee (-26 modifier) | Not verified: the Physician Fee Schedule look-up could not be accessed. Leaving it out understates total cost, so break-even values are a lower bound in that respect |
| Commercial insurance prices | No citable national source used. The ×1.5 and ×2 multipliers in `costs.yaml` are illustrative and unsourced |
| Plasma p-tau217 test price | No Medicare Clinical Laboratory Fee Schedule rate could be verified. Plasma is analyzed without a cost |
| Downstream costs (visits, treatment, harms of false positives beyond the threshold weight) | Out of scope |

# Module 12: Trial design for a breast cancer risk signature

*Folders:* `assignment/` has my graded work (notebook, report, figures and data); `toy models/` has the course's toy and real-data walkthrough notebooks (not graded).

*Name:* Dhairya Bhatia

*Disease:* breast cancer (node-positive primary breast cancer), the disease of my Module 8 work and Portfolio 3.

*Files:*

- `BIOT6900_Module12_Graded_ClinicalTrials.ipynb`: the graded notebook. Every TODO is filled in and it runs top to bottom. I added cells for the threshold comparison, the treatment effect in each risk group, a proportional-hazards check, trial size for each threshold, the registry totals and competing trials, sites needed, and a sensitivity analysis.
- `Module 12 trial design.pdf`: the trial design document (`.docx` is the editable version).
- `figures/`: the figures in the document, written by the notebook.
- `ctgov_*cache.csv`: the ClinicalTrials.gov pulls, written by the notebook so it can run offline.

*Data:*

- *Cohort:* GBSG-2 (German Breast Cancer Study Group 2), 686 patients, real data shipped with `lifelines`.
- *Endpoint:* recurrence-free survival.
- *Signature:* the course's provided stand-in score, because I have no per-patient signature from Parts I and II (Module 8 looked at one gene, EPCAM, in single cells).
- *Registry:* ClinicalTrials.gov API v2.

*What did not run or is different:*

- Hormone therapy is not randomised in this data set: treated patients were older and more often postmenopausal. So the treatment-by-signature interaction can be confounded. The notebook shows the comparison.
- The enrolment inputs (30 sites, 0.5 patients per site per month) are assumptions. The sensitivity table shows how the answer moves with them.

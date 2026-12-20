# Sizing, qualification and local-axis diagnostics

Run from the root of **Data and Code** with Python 3.10 or later. Only the standard library is required. Replace the relative script location with its actual location if necessary.

```text
python -B extended/mass/mass_diagnostics.py --root . --output ../work/mass_recheck
```

The supplied CSV files in `tables` are the reference outputs. Use a separate destination when regenerating them. The script reads the 48 archived design records, both sets of sections, the screening traces, the final envelopes and the geometry tables. It checks for matching nominal and common designs, recomputes areas and moments of inertia from diameters and thicknesses, reconstructs lengths from coordinates, and checks the masses and interval endpoints. Numerical comparisons use an absolute tolerance of 1e-8 in the reported units or a relative tolerance of 2e-10. The geometry and archive checks are specific to this study. No finite element solution is performed here.

## Tables and interpretation

- `trace_checkpoints.csv` and `budget_summary.csv` use the minimum feasible mass among the first 8, 16, 24 and 32 charged calls of each recorded trajectory. Coordinate coverage is the number of distinct group indices with a charged coordinate proposal divided by the number of physical section groups. Simultaneous changes can affect every group. Coverage below one does not imply that any section was held constant. The 24-to-32 drop is 100 times the difference in best masses divided by the best mass at call 24. The 28-to-32 drop uses call 28 as the reference.
- `rankings_by_stage.csv` and `ranking_summary.csv` distinguish those four 10-degree search checkpoints from `Qualified`, which uses the separately validated and, where needed, repaired vectors. The checkpoints are nested observations from the same searches. A1 holds the panel count fixed. A2 selects the smallest observed mass for each layout from the three counts in its block. The one-percent flag compares the two observed masses via 200 times their difference, X3 minus Lambda, divided by their sum. It does not test the minimum-mass hypothesis.
- `qualification.csv` separates the three coarse and six final full-circle stability trials per principal design. Peak ratio and damage are calculated over the three final refined response envelopes. `mass_intervals.csv` uses a relaxation of slenderness alone for each lower bound and the principal qualified vector for each upper bound. A2 minimizes each endpoint independently. The minimum reduction assumes the Lambda lower bound could rise to the observed Lambda mass.
- `brace_restraint.csv` and `restraint_summary.csv` give kL/(EI) for the two spring settings, counting each physical brace once. L is its span in mm, E is 206000 MPa, I is in mm to the fourth power and k is converted from MN m/rad to N mm/rad. T1 denotes X3 and T4 denotes Lambda. `thickness_summary.csv` distinguishes the parametric tube library, the relaxed group choices and the two qualified assignments.
- `auxiliary_axes.csv` and `axis_summary.csv` address the separate 40-pair catalogue study. The script reads `geometry_members_angles.csv` under `Figure_Source_Code/figures/F02_geometry_coverage/data` and applies the criterion in `lt_rotation_matrix.m`. For an absolute vertical direction cosine above 0.95, the global X axis replaces global Z as reference. The signed tilt in degrees is the arcsine of the vertical component of the local y unit vector. Affected X3 counts indicate which upper masses are associated with a reference switch on at least one brace. The physical axes remain fixed.

The extended searches and their fixed-vector checks are separate from the original 32-call campaign. The tables here preserve the initial comparison domain and its original bounds.


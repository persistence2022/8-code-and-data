# Joint restraint, interaction and directional sensitivity

Run `python -B biaxial_diagnostics.py --root "path/to/Data and Code" --output "path/to/new/output"` with Python 3.10 or later. If the current directory is the data archive root, omit `--root`. Use a fresh output directory outside that archive. The seven reference CSV files are in `results`. Only the Python standard library is needed.

These are secondary calculations on retained linear elastic buckling results under load case 3. The program reads numerical brackets and section dimensions. It does not solve new equilibrium or eigenvalue problems. The comparisons are descriptive. Meshes, repeated directions and overlapping rectangles share designs and states.

## Definitions

The two indices in LL, HL, LH and HH refer to axes 2 and 3 in that order. Each row supplies the low and high stiffness on each axis in kN m/rad. Inf denotes tied rotations. The four corner columns contain critical load factors at bracket midpoints. Denote those values by a, b, c and d in the order above.

- The two separate increases from LL give b and c. The product baseline predicts b*c/a at HH. The additive baseline predicts b+c−a. Both are diagnostic comparisons.
- ChangePct columns use 100 times the change relative to the initial factor. Baseline changes and combined changes start at LL. ErrorPct columns compare the predicted HH factor with the computed HH factor using the latter as denominator. A negative error denotes underestimation.
- LogInteraction equals ln(a*d/(b*c)). A positive value means that the product prediction lies below d. OppositeSigns compares the signs of the product and combined changes.
- GammaPct equals 100*((a+d)/(b+c)−1). Its common-trial-field interpretation requires one fixed axial force field, a common admissible space and positive geometric work. Gamma columns are left blank for changing force fields, tied-axis comparisons and directional minima.
- Endpoints are propagated before counting signs or threshold crossings. Decimal arithmetic uses 48 significant digits. The log uses a double-precision conversion. Each sign is +1 or −1 if the corresponding bracket lies strictly on one side of zero and 0 otherwise. The brackets represent the supplied factor resolution. They exclude model uncertainty and do not constitute rigorous error bounds on the structural solution.

## Tables and inputs

1. `design_contrasts.csv` uses `results/mechanics/common_restraint/common_factors.csv`. The 48 selected designs exclude the two C005 controls. Stiffness increases from 2500 to 25000 kN m/rad on both axes. Each design, mesh and angle has one equilibrium result and two results with the forces fixed at LL or HH. The min2 rows take each corner's minimum over 30 and 60 degrees before forming the equilibrium contrasts.
2. `summaries.csv` groups the results by mesh, layout, direction and force selection. The suffixes D and V identify development and evaluation blocks. Each omit row excludes a single geometry block with all six of its designs and recomputes the summaries on the remaining 84 design–direction combinations. The suffixes X330 and X360 refer to X3 at 30 and 60 degrees. Gamma counts apply only where the underlying coefficient is defined.
3. `thresholds.csv` gives the number of decreases strictly larger than each illustrative cutoff expressed in percent. SingleAxis uses four directed edges per row. Product uses the separate-ratio prediction from LL. Ambiguous counts the cases whose brackets cannot resolve the cutoff. The cutoffs define descriptive groups.
4. `c005_rectangles.csv` takes every pair of levels on each axis from 250, 1000, 2500, 10000 and 100000 kN m/rad. Each field and mesh gives 100 rectangles for each layout and direction. Adjacent identifies neighbouring levels on both axes. Equilibrium values come from `results/mechanics/paired_restraint/crossed_factors.csv`. At four subsegments per member, the fixed P0 field comes from the primary entries of `states.csv` in BiaxialDirectory. P0 denotes the original released axis 2 and tied axis 3 at the specified direction.
5. `c005_sampled_angles.csv` uses the formal states in PhysicalSpringsDirectory at four subsegments per member. Axis 2 changes from 2500 to tied and axis 3 from 2500 to 25000 kN m/rad. This differs from the main design grid. Min12 covers 0 to 330 degrees in 30-degree increments. The Angles columns list sampled directions whose lower endpoint does not exceed the minimum upper endpoint. Both min2 and min12 describe sampled minima. Fixed P0 forces depend on direction. The two directory names are resolved through `inputs/archive_selection.json`.
6. `brace_restraint.csv` uses `inputs/mass/physical_members.csv`, `inputs/mass/catalogue.csv` and `results/mass_analysis/section_vectors.csv`. Each physical brace is counted once. The program reconstructs length and second moment of area and evaluates k*length/(E*I) with E = 206000 N/mm². It excludes legs and crossbars.
7. `checks.csv` reports numerical differences from the archived `separate_steps.csv` and `mode_bounds.csv`, mesh sensitivity of the equilibrium product error, shared states with overlapping brackets and the brace count. PP denotes percentage points. A failed consistency check stops the program.

Run `python -B verify_diagnostics.py --results "path/to/new/output"` to check the summary counts, interval ordering and identities against the supplied results. This check is intended for the retained dataset. New model results can change the expected values.


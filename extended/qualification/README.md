# Fixed-vector checks after extended sizing

The four design cases combine X3 and Lambda bracing with D04 at three panels and V03 at four panels. Two orders of coordinate visits start from the small initial sections in each case. All other search settings are held fixed. The search stops at the first applicable stopping criterion, with at most 128 charged evaluations and four coordinate sweeps.

## Reproduction

Use MATLAB R2024b in a writable copy of **Data and Code**. Add the folders containing `extended_search.m`, `reverse_search.m` and `qualify_extended.m` to the MATLAB path. From the archive root run the following commands, substituting an existing directory of eight trace CSV files for `budget` to skip the extended searches.

```matlab
root = pwd;
addpath(fullfile(root,'extended'),fullfile(root,'extended','qualification'));
workspace = tempname;
mkdir(workspace);
budget = fullfile(workspace,'budget');
checks = fullfile(workspace,'checks');
extended_search(root,budget,1:4);
qualify_extended(root,budget,checks);
disp(budget)
disp(checks)
```

The fourth, optional argument of `qualify_extended` is 1 for X3 or 2 for Lambda. The two batches can run in independent sessions. Run the following command from the archive root with Python 3.10 or later, replacing the path arguments with the actual locations. The script uses only the standard library.

```text
python -B extended/qualification/summarize.py --root . --budget path/to/budget --checks path/to/checks --output ../work/qualified_extensions
```

The four reference `*_checks.csv` files in `tables` can also be passed as the checks directory. The archived traces and four check tables suffice for the Python stage.

## Interpretation

- In each trace the selected assignment is the lightest feasible vector in the 10-degree search, with the first such vector retained on a tie. The MATLAB script checks the vector length and recomputes mass. Identical assignments from the two orders in the same case are evaluated once and marked `both`. Every distinct terminal assignment is tested at each of the three restraints. The vector is never repaired.
- The local function `measure` is the one used by `code/analysis/matlab/alternate_start.m`. `Ratio1` and `RatioHalf` use 1 and 0.5 degree direction spacing. `RatioFine` retains 0.5 degree spacing and refines the fatigue grid to 48 fibres and nine stations. `DamageHalf` and `DamageFine` follow the corresponding two grids. `ModeFine` identifies the governing response in the fine envelope. It does not classify the separate continuous-direction energy test. `N4Pass` and `N8Pass` report that test at four and eight subsegments per member. The response and stability checks must all pass in all three scenarios to obtain a new common upper bound. Failure at one scenario never suppresses results for another scenario.
- `search_checkpoints.csv` and `screening_comparisons.csv` refer to searches at 32 and 64 calls and at termination. The first 32 forward proposals are checked against the archived principal campaign. Only the terminal assignments are requalified here. The comparison is 200 times the difference in X3 and Lambda masses divided by their sum. `BothPass` is the joint qualification flag for the pair of terminal assignments.
- `unique_scenario_results.csv` concatenates the checks with duplicate endpoints counted only once. All rejected cases remain in the table. `selective_updates.csv` takes the lower of the archived common upper bound and any passing new terminal mass, with the original lower bound unchanged. A1 uses the fixed panel count. A2 minimizes the endpoints separately over the original three counts in each block. Only one count per block received extra search effort. The A2 updates measure sensitivity to additional feasible designs at the selected counts.

## Fatigue locations in the four-panel V03 Lambda case

After the MATLAB checks above, run this optional comparison using the principal assignment and the two terminal vectors.

```matlab
fatigue_locations(root,checks,checks);
```

`fatigue_by_member.csv` contains the maximum summed marginal damage of each member and the contributions of the two channels evaluated at that same site and direction. `peak_sites.csv` gives one governing member per scenario using the solver's selection among equal maxima. Symmetry can make several members numerically indistinguishable. Station fraction zero corresponds to end I. The output is compared with the full-envelope peak in the principal and terminal archives. Changes in this comparison involve multiple section groups. The results describe the screening model, with no inference about fatigue life under a synchronized multichannel history.


For a check of the symmetry and local exceedances, run the following additional command after generating the two member and site files.

```text
python -B extended/qualification/fatigue_groups.py --root . --checks path/to/checks --output ../work/qualified_extensions
```

`fatigue_groups.csv` reports the governing group, all members within 1e-10 of its peak damage, and the number of fourth-panel crossbars with damage above 1.000001. The torque-channel fraction uses the selected global peak site. The values are computed on the prescribed fibre and direction grids.

Group 11 contains 16 physical crossbars on two rings. The lower ring contains elements 33 through 40 at elevation 66.142 m. The upper ring contains elements 41 through 48 at elevation 81.900 m. Run the Python command above from the data root or pass the root explicitly via `--root`.

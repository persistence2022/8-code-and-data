# Finite biaxial springs in the C005 Abaqus model

The comparison uses C005 under LC3 at 30 degrees, eight B33 elements per physical member and two layouts (T1 for X3, T4 for Lambda). Each layout has four equilibrium cases. The first letter refers to axis 2 and the second to axis 3. L and H denote 2500 and 25000 kN m/rad. Two additional Lambda cases A and B use 10000 and 100000 kN m/rad on axis 2 at 250 kN m/rad on axis 3. They check the endpoints of the largest decrease in the C005 single-axis study. The two endpoint settings were selected after the original calculations.

## Model

The archived `checks/independent/tower_jobs/core_C005_T*_k2_2500_k3_Inf_a30_n8` decks and their endpoint tables supply the B33 geometry, section properties, local axes, rotations, supports, rigid top, gravity and applied loads. The generator replaces the connection equations and spring definitions. Both local bending rotations have finite restraints. For each bending axis the generator introduces a scalar coordinate equal to the projection of the difference between the member and joint rotation vectors onto that axis. A SPRING1 element acts on the scalar coordinate with stiffness converted to N mm/rad. A separate equation equates the translations at each duplicate beam end and its joint for each translation component. The original torsion condition is retained. For tied torsion the generator eliminates the dominant rotational component from both spring equations. Inactive degrees 1 through 5 at auxiliary nodes are omitted from the boundary list.

Abaqus/Standard 2025 ran each job with a limit of two CPUs. The linear perturbation step scales self-weight and master-node loads together. The subspace method requests ten roots, thirty iteration vectors and at most 100 iterations. The lowest positive value among the ten returned roots is used. The program reads the converged iteration in the message file, retains its seven significant digits, and compares the ten signed values against the lower-precision data file. The two solvers use the same tower geometry, loads and physical assumptions. The comparison uses the lowest positive factor in the returned set.

## Reproduce the comparisons from the retained tables

The following examples use PowerShell from a directory containing the two Python scripts and the CSV files. Supply your own paths for the data archive and temporary work. Use a fresh work folder outside the archive.

```powershell
$root = Resolve-Path 'PATH/TO/Data and Code'
$work = 'PATH/TO/NEW/WORK'
New-Item -ItemType Directory -Path $work | Out-Null
Copy-Item -LiteralPath 'input_manifest.csv','roots.csv' -Destination $work
python -B collect.py --root $root --work $work --tables-only
```

The calculation uses Python 3.10 or later with its standard library. It recreates `factors.csv` and `contrasts.csv`. The reference values are midpoints from `results/mechanics/common_restraint/common_factors.csv` and `results/mechanics/paired_restraint/crossed_factors.csv` at the same equilibrium settings. A signed relative difference is 100 times the ratio of the Abaqus factor to the reference factor minus 100. For factors a, b, c and d in the order LL, HL, LH and HH, the product error is 100 times (b*c/(a*d) − 1) and C23 is ln(a*d/(b*c)). Change percentages refer to the starting factor. Differences between two percentages are in percentage points. The eleven contrasts share endpoints.

## Regenerate ten input decks and solve

Use a licensed Abaqus installation. Set the paths as above with a different, fresh work directory. Run jobs sequentially. The original data package is read only.

```powershell
python -B write_decks.py --root $root --work $work
Push-Location -LiteralPath $work
try {
    foreach ($case in (Import-Csv -LiteralPath 'input_manifest.csv')) {
        abaqus "job=$($case.Job)" cpus=2 interactive
    }
} finally {
    Pop-Location
}
python -B collect.py --root $root --work $work
```

Compare the SHA-256 digests of regenerated input decks with `input_manifest.csv`. The collection script reads the solver message and data files, checks job completion and counts converged roots. For X3, the first positive roots at LH and HH occur at mode indices 4 and 6, respectively.

The maximum absolute relative factor difference was 0.07423% for X3 at HH. The Lambda A-to-B change was −0.28533% in Abaqus and −0.28531% in the reference calculation.


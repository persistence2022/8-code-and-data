# Incompatible buckling modes at nearly equal critical loads in lattice wind turbine towers

Repository location [https://github.com/persistence2022/8-code-and-data.git](https://github.com/persistence2022/8-code-and-data.git)

The repository root corresponds to the local **Data and Code** folder. Run the commands below from that directory unless a different working directory is specified. The archive contains model inputs, analysis programs, numerical results and editable figure sources. Once the software dependencies are installed, the calculations run offline.

## Check the supplied results

Use Python 3.12 without optimisation. The first two commands use the standard library. Choose a new output directory outside the archive.

```text
python -B verify_package.py
python -B extended/reproduce_tables.py --output ../recheck
```

The first command verifies lengths and SHA-256 digests against `package_files.csv`. The second reconstructs 29 tables from the supplied numerical results, checks the ten regenerated Abaqus input decks against their recorded digests and writes `../recheck/table_checks.csv`. It compares headers, row order and text fields exactly. Both the absolute and relative tolerances for numeric fields are 1e-10. This stage uses retained results, including the Abaqus roots. It launches no finite element solver. The sections below describe separate solver reruns.

For Tables S22–S24, the geometric work test, the brace stiffness distribution and Figure 7, see the sections on independent tower solutions, modal interpolation, member scales and Figure 7 below.

For Tables S27 and S28, see the [equilibrium calculations](extended/equilibrium/README.md) and [mechanical comparisons](extended/mechanical_controls/README.md). They give the inputs, output columns and commands for Sections S9.11 and S9.12.

For Tables 5 and 6 and Tables S25 and S26, use the final sections on modal sampling and governing loads. They also cover the continuous bounds, the work comparison in Section S9.7 and the fatigue sensitivity in Section S6.1.

## C005 spring ranges

Run `python -B range_example.py` to read `extended/mechanics/results/c005_rectangles.csv` and print the results for equilibrium at both mesh densities and for the fixed-force field P0 at four subsegments. The script uses the Python standard library.

For equilibrium at eight subsegments, 320 of 400 rectangles have all four factors above unity. Their error intervals identify 32 overestimates and 288 underestimates. For X3 at 30°, raising the axis 2 stiffness from 2.5 to 100 MN m/rad increases the factor by 5.239741%, 0.714971% and 33.426452% at axis 3 stiffnesses of 1, 10 and 100 MN m/rad, respectively. The product errors for upper axis 3 stiffnesses of 10 and 100 MN m/rad are +4.492649% and −21.125280% when the lower stiffness is 1 MN m/rad.

## Scalar correction in Table 4

Run the following command after reconstructing the tables.

```text
python -B extended/scalar_fit.py --input ../recheck/mechanics/design_contrasts.csv --output ../recheck/scalar_fit.csv
```

To use the supplied contrasts directly, omit `--input` and its argument. The reference output is [extended/scalar_fit.csv](extended/scalar_fit.csv). The 18 rows give nine groups for each mesh. A pair consists of a section assignment and a load angle. Each mesh covers 48 assignments at 30° and 60° under equilibrium loading. The layout, angle and D or V subsets overlap with the pooled sample.

For each pair the product ratio is `p = HL × LH / (LL × HH)`. With minimum and maximum ratios `l` and `h`, the minimax multiplier `OptScale` is `2 / (l + h)`. Its largest absolute percentage error is `OptWorstPct = 100 × (h − l) / (h + l)`. The bounds `OptLowerPct` and `OptUpperPct` propagate the numerical endpoints of the ratios. The signed error for multiplier `c` is `100 × (c × p − 1)`. The unscaled median uses signed errors. The applied median uses their absolute values. For V, `AppliedScale` is the D multiplier at the same mesh density. For every other row, `AppliedScale` equals that row’s `OptScale`. The column `AppliedOver10Pct` counts absolute errors strictly greater than 10%.

## Article figures and design identifiers

[extended/figure_map.csv](extended/figure_map.csv) links Figs. 1–7 and S1–S15 to their native sources. The source stems for Figs. 1–5 use assets F01, F16, F17, F21 and F22. Append `.pptx` for F01 and `.fig` for each MATLAB asset. Figure 6 uses a Python script. Figure 7 is an editable PowerPoint drawing of the modal data. The `PowerPointPanel` and `VectorAdjustment` columns identify separate schematic sources and vector processing steps. See the artwork and Figure 7 sections for export instructions.

- The main set comprises 48 fixed section assignments across eight geometry blocks (D01–D04 and V01–V04), three panel counts per block and two layouts per count. In `D04_N03_T1`, D04 identifies the block, N03 denotes three panels and T1 denotes X3 bracing. T4 denotes Λ bracing. The selected assignments are listed in `results/mass_analysis/section_vectors.csv`.
- C005 is a separate reference geometry in the 40-pair study. Its two layouts provide the detailed stiffness grids and independent solver comparisons. The D labels in `inputs/inherited_prediction` belong to a separate training set.
- LL, HL, LH and HH give the local axis 2 and axis 3 restraints in that order. In the principal comparison L and H are 2,500 and 25,000 kN m/rad. The C005 tables specify their own levels. Fixed-force comparisons use the same axial forces at all four corners. Equilibrium calculations update them for each setting. Repeated directions, meshes and spring settings share physical designs.

## Data for the additional calculations

All paths in this table are relative to `extended`.

| Analysis | Inputs and outputs |
| --- | --- |
| Biaxial response and diagnostic contrasts | [mechanics/README.md](extended/mechanics/README.md) explains the seven tables in `mechanics/results`, including equilibrium prediction errors and fixed-force comparisons. |
| Midpoint comparison | The 96 files in `midpoint` give 384 results for the 48 assignments, two meshes, two directions and two axial force fields. Both rotational springs are 13,750 kN m/rad at the midpoint. `bound_comparison.csv` pairs each result with its four corners. |
| Directional intervals (Table S19) | The 32 files in `polygon` cover X3 and Λ in D04 with three panels and V03 with four, two meshes and four spring settings. Each calculation uses 14 distinct load rows and two regular 24-sided polygons. `envelope_comparison.csv` combines the outer lower and inner upper endpoints. |
| Independent solver comparison | [abaqus_check/package/README.md](extended/abaqus_check/package/README.md) gives the ten finite-spring cases, deck regeneration and Abaqus/Standard 2025 commands. |
| Mass searches (Table S20) | [mass/README.md](extended/mass/README.md) covers the principal 32-call campaigns. The eight additional traces in `budget` cover two visit orders for the four cases in Table S19. `budget_comparison.csv` records the best screening masses at 32 and 64 charged calls and at termination. |
| Qualification and fatigue (Tables S20 and S21) | [qualification/README.md](extended/qualification/README.md) explains the six distinct terminal assignments, 18 scenario checks and the V03 four-panel Λ fatigue probes in `qualification/tables`. Only assignments that pass qualification contribute to feasible upper bounds. |

## Recompute the additional solutions

Use a separate writable copy of the archive and a fresh sibling directory named `new_solution`. Run these commands from **Data and Code** in MATLAB R2024b. The polygon indices select the four design cases above at four and eight subsegments per member. The 96 midpoint tasks and eight polygon tasks each write their own files.

```matlab
root = pwd;
addpath(fullfile(root,'extended'),fullfile(root,'extended','qualification'));
work = fullfile(fileparts(root),'new_solution');
mkdir(work);
additional_solutions(root,fullfile(work,'midpoint'),'midpoint',1:96);
additional_solutions(root,fullfile(work,'polygon'),'polygon',[1 2 3 4 7 8 9 10]);
extended_search(root,fullfile(work,'budget'),1:4);
qualify_extended(root,fullfile(work,'budget'),fullfile(work,'checks'));
fatigue_locations(root,fullfile(work,'checks'),fullfile(work,'checks'));
```

Reconstruct the summaries from these new calculations with Python. The four corners for the midpoint comparisons and the original 32-call traces for matching the forward searches come from the principal archive.

```text
python -B extended/compile_results.py --inputs ../new_solution --output ../new_solution/comparisons
python -B extended/qualification/summarize.py --root . --budget ../new_solution/budget --checks ../new_solution/checks --output ../new_solution/responses
python -B extended/qualification/fatigue_groups.py --root . --checks ../new_solution/checks --output ../new_solution/responses
```

The following sections describe the underlying campaigns and link each analysis to its input data and figure sources.

## Start with a working copy

Use a short writable path. Keep the downloaded copy intact and run full campaigns in a separate copy. Some campaigns write local subdirectories under `results` and `checks`. Choose a new output folder for each run. The examples use temporary directories for the short MATLAB calculations and a sibling directory called `work` for Python outputs.

The numerical entry targets MATLAB R2024b on Windows (64 bit). The MATLAB calculations use the bundled project functions. Parallel Computing Toolbox enables up to four workers for mass searches in a clean session. Use `setenv('LATTICE_WORKERS','1')` in MATLAB to run the mass search serially. An empty value restores the default. For a workstation running concurrent jobs, use `setenv('LATTICE_FACTOR_THREADS','1')` to limit linear algebra to one thread in the four stiffness campaigns, the brace model reconstruction and the alternative start calculation. The accepted values are 1 through 4, with 4 as the default. The entry restores the previous thread limit on exit. Use a fresh working copy to compare thread counts without reusing existing solutions. Licensed MATLAB and Abaqus installations are external. The independent numerical scripts use Python 3.12. Several scripts require NumPy. The vector export utilities use pypdf and lxml. The basic package and endpoint calculations use the Python standard library.

```text
python -m pip install numpy==2.3.5 pypdf==6.21.4 lxml==6.1.1
python -B verify_package.py
```

The inventory `package_files.csv` lists relative paths, lengths and SHA256 values. It excludes itself and Git administrative files. The supplied Git attributes preserve file bytes during checkout. The integrity test applies to the supplied tree before calculations.

Open MATLAB at the root and run the following commands.

```matlab
root = pwd;
out = tempname;
mkdir(out);
basic = run_reproduction('smoke',fullfile(out,'basic'));
tables = run_reproduction('analyze-archives',fullfile(out,'tables'));
```

The first command that calls the entry solves a pinned beam at three mesh densities and a C005 tower state, extracts six Ritz modes, prepares a D01 design and tests its harmonic compression and direction coverage. The second call reconstructs the mass, spring and biaxial tables from selected numerical outputs. The paths in `inputs/archive_selection.json` identify these calculations. Stored search results serve as inputs to this reconstruction. A fresh analysis records a new computational context.

## Data and units

* `inputs/raw_originals/workbooks` contains the supplied marginal moment spectra in `Markov_matrices.xlsx` and tubular section information in `Tubular.xlsx`. The two spectra contain ranges and cycle counts for separate load channels.
* `inputs/raw_originals/gravity_designs` contains twelve supplied designs. Paths in the configuration point to portable locations. Workbook author and revision fields are empty. The scientific values and workbook formulas are preserved. The file `source_map.json` links these source inputs to their model counterparts under `vendor`.
* `inputs/mass` contains the geometry registry, section catalogue, member connectivity and model inputs for 48 designs. T1 denotes X3 and T4 denotes Λ. The suffix N followed by an integer identifies the panel count. D01 through D04 and V01 through V04 identify the eight geometry blocks.
* `results/mass_analysis` contains the qualified designs, individual section assignments, lower and upper masses, panel choices and comparison intervals. The selection of a panel count is repeated separately for each bound and layout. A1 holds the count fixed. A2 allows each layout to choose its count. The 32 common comparisons and 32 nominal comparisons share the same geometries.
* `results/mass_sampling` contains the damage and response envelopes. Each of 48 section vectors is evaluated for three prescribed joint conditions. The fine grid contains 48 circumferential fibres and nine axial stations.
* `results/directional` contains the angular coverage calculations. Rows 3 and 5 of the load table coincide, as do rows 9 and 13. Load rows, angles and numerical meshes are linked conditions on a design.
* `results/mechanics` contains the C005 spring grids and modal records. The column `Segments` counts numerical subsegments per physical member. Positive axial force denotes compression. The units are mm, N, N mm, MPa and kg. Multiply kN m/rad by one million to obtain N mm/rad. Divide kg by 1000 for tonnes.
* `inputs/inherited_prediction` contains the 12 training families and 40 evaluation families of a separate ridge regression. Training IDs starting with D belong to the prediction experiment. The same letters denote different geometries in the eight mass blocks. Match studies using the panel count, base diameter and taper. The 40 evaluation pairs are the 40 geometries used for catalogue transitions, including C002, C005 and C014.
* `checks/independent` contains the beam and tower input decks, extracted quantities and independent comparisons. The selected eigenpair table gives the positive factors for five extractions of three tower states. A fresh solver run requires Abaqus/Standard and an Abaqus Python environment with odbAccess.

## Brace geometry and alternative starting sections

The panel model keeps the tower height, base diameter and taper fixed within a block. Rebuild the two layouts at every panel count from 2 to 20 and evaluate the second set of section assignments with the following MATLAB commands.

```matlab
panels = run_reproduction('brace-models',fullfile(out,'panels'));
starts = run_reproduction('alternate-start',fullfile(out,'starts'));
```

The first call constructs 304 physical models. Each of the 3344 groups uses the longest brace in the panel for slenderness and the sum of the brace lengths for mass. The two outputs are `model_braces.csv` and `model_ratios.csv`. The independent formulas for the taper and the catalogue search are implemented in Python.

```text
python -B code/independent/brace_geometry.py --output ../work/geometry
python -B code/independent/brace_transition.py --output ../work/geometry
python -B code/independent/panel_comparison.py --equations ../work/geometry --output ../work/geometry
python -B code/independent/effective_length.py --input ../work/geometry --output ../work/geometry
python -B code/independent/assignment_contrasts.py --output ../work/starts
```

The first program uses the physical coordinates of the 48 selected layouts. In `mass_partition.csv`, each mass difference subtracts the mass of the Λ lattice from that of X3. A shift subtracts this difference for the small start from the corresponding difference for the mid start. The brace part is the sum of a length term and a mean area term. The two starts refer to the same geometry and loading.

The second program computes the continuous transition in each block and the discrete catalogue choices in all 152 pairs. The third compares the same quantities with the independently generated models in `results/brace_geometry`. To compare fresh model outputs, add `--models` followed by the path to the MATLAB panels directory. The fourth finds the last X3 effective length factor for which its grouped catalogue braces weigh less than the Λ braces. The latter have a fixed effective length factor of one.

The second MATLAB call reads the two section vectors retained after the nominal response search for each layout. Two small start controls and 48 mid start vectors each undergo three restraint conditions. The vectors remain fixed during this comparison. The three response columns `Ratio1`, `RatioHalf` and `RatioFine` use one degree spacing, half degree spacing and half degree spacing with denser fatigue sampling, respectively. The last grid contains 48 fibres and nine stations. The two stability columns require a positive energy bound over all directions at four and eight subsegments per member. A response failure and an unresolved stability test occupy separate columns.

The last Python command reads `results/section_starts/alternate_envelopes.csv`, matches the two controls to the common design study and reconstructs all member masses from coordinates and tube dimensions. Use `--input` followed by the complete path to a fresh `alternate_envelopes.csv` to repeat this step with new calculations. The 1428 group assignments are listed in `start_vectors.csv`. In `start_order.csv`, A1 holds panel count fixed and A2 selects the lightest passing design of each layout in a block. Only pairs passing under both starts contribute to the reversal count. The one percent screen compares the actual masses of two designs. A bound on minimum mass also requires the competing lower bound.

## Mass targets and joint restraint

```text
python -B code/independent/mass_targets.py --output ../work/mass
python -B code/independent/paired_stiffness.py --output ../work/effects
python -B code/independent/restraint_map.py --output ../work/maps
python -B code/independent/common_interventions.py --output ../work/common
python -B code/independent/connection_paths.py --output ../work/paths
python -B code/independent/joint_patterns.py --output ../work/patterns
python -B code/independent/axis_interaction.py --output ../work/interaction
python -B code/independent/layout_switches.py --output ../work/rankings
python -B code/independent/separate_steps.py --output ../work/independent_steps
```

The first program reconstructs the section masses using physical spans, computes matched and independently selected bounds and writes three CSV files. The mass targets use the ratio 1.99/2.01. In `mass_targets.csv`, `MinReduction_pct` uses the qualified mass of Λ as the highest possible lower bound. `FixedLowerReduction_pct` holds the present lower bound fixed. The denominator in each case is the current qualified mass of X3.

The second program reads `results/mechanics/paired_restraint/crossed_factors.csv` and `crossed_secants.csv`. In the factor table, K2 and K3 set the stiffness operator. ForceK2 and ForceK3 set the equilibrium force field. The two endpoints of each numerical bracket locate the first loss of positive energy on the specified mesh. Each adjacent pair has two orders of changing the elastic operator and the forces. The program recomputes both orders, their averages and the net logarithmic secant. It also compares the 100 equilibrium brackets at four subdivisions with the reference grid in `results/mechanics/biaxial`. The output `paired_summary.csv` groups the comparisons by layout, direction, mesh and varying axis. A positive loss is a reduction in the critical factor relative to the lower stiffness.

The third program assigns each C005 step to a map category. For gains, the axial force change can help at both endpoints, oppose the gain at both endpoints or have opposite effects. A net loss is identified separately. Each map represents 40 single axis increments for one layout and direction. The grids use kN m/rad and the axis labels in the map use MN m/rad.

The fourth program reads `results/mechanics/common_restraint/common_factors.csv`. The 48 designs qualified under three restraints are evaluated at the four combinations of 2500 and 25000 kN m/rad, using LC3 at 30 and 60 degrees. The C005 pair is retained as a separate control. The two equal settings are qualification cases. The mixed settings isolate changes about one axis at a time. For each angle and mesh, four equilibrium states supply the operators and axial fields for ten exchanges. Four single axis changes and one simultaneous change are compared per design and direction. The matrices use identical geometry, sections and gravity within each comparison.

The outputs are `common_steps.csv`, `common_summary.csv` and `mass_and_factor.csv`. The first two distinguish changes about one axis from simultaneous changes. In the steps table the direct, field and net columns are differences of natural logarithms. Divide these increments by the natural logarithm of 10 to obtain the corresponding secants. For a simultaneous change the denominator refers to a common scaling of both stiffnesses. The third compares the lighter qualified design with the design having the larger equilibrium factor for the stated load. The two mesh densities repeat the same comparisons.

The fifth program checks the signs using exact products of the decimal bracket endpoints. It writes `equilibrium_paths.csv` and `layout_order.csv`. For each path, the stiffness about axis 2 appears first in the corner labels. L and H correspond to 2500 and 25000 kN m/rad. The mixed difference is the natural logarithm of the ratio of two products. The numerator uses the factors at LL and HH, and the denominator uses HL and LH. A positive layout code favours X3, a negative code favours the lambda layout and a zero means an unresolved order. The mass comparison favours lower mass. The factor comparison favours a larger critical load factor.

The sixth program groups the equilibrium responses by layout, angle, axis and fixed stiffness. In `axis_effects.csv` the sign of the average force effect is distinct from the signs of the two separate exchanges. In `path_effects.csv`, a path increases only when both steps raise the factor. In `design_ratios.csv` the range refers to the four ratios of the X3 factor to the Λ factor at two angles and two equal restraints, using the bracket midpoints. The outer endpoints retain the numerical bracket widths.

The seventh program uses `common_factors.csv` to compute the interaction between the two restraint changes. In `axis_interaction.csv` the equilibrium column group uses the field at each corner. `FixedLL` and `FixedHH` hold the field at the lower and upper equal stiffness settings, respectively. The `Update` columns subtract a fixed field log contrast from the equilibrium log contrast. The single common factor cancels before propagation of the brackets. The ratio columns give the exponential of the corresponding log values. The sign code is one above unity, negative one below unity and zero for overlapping brackets. For a fresh calculation provide the folder containing `common_factors.csv` with `--input`.

The eighth program compares the two layouts at LL, HL, LH and HH. For each layout it uses equilibrium forces, its own LL forces or its own HH forces. `layout_factors.csv` gives the ratio of critical factors for X3 relative to Λ. Its sign column compares this ratio with unity. `layout_switches.csv` counts changes in order. Use `--input` to select a directory containing `common_factors.csv` and `design_ratios.csv` when working with freshly calculated factors.

The ninth program uses the two responses relative to LL to construct the product for separate stiffness increases. It compares the product with the response at HH relative to LL. `separate_steps.csv` gives signed changes in percent, their endpoint bounds and a flag for opposite signs. Equilibrium and fixed field comparisons appear on separate rows. A fixed field belongs to one design, direction and mesh.

To regenerate the factors from the structural models, run the following calculations in MATLAB. For the first calculation, supply its output path with `--input` to both `paired_stiffness.py` and `restraint_map.py`. For the second, supply its path with `--input` to `common_interventions.py`. For a fresh path calculation, copy the regenerated `common_factors.csv` to the same directory as the newly computed `common_steps.csv` and `mass_and_factor.csv`. Supply that directory as `--input` to `connection_paths.py`. Write the outputs of the latter calculation to that directory as well, then supply the same directory as `--input` to `joint_patterns.py`. Keep the directories of the supporting mass and biaxial solutions available as identified by `inputs/archive_selection.json`.

```matlab
effects = run_reproduction('crossed-restraint',fullfile(out,'effects'));
common = run_reproduction('common-restraint',fullfile(out,'common'));
```

## A common trial field at the two mixed stiffnesses

Use the same root and output conventions. The MATLAB call reconstructs the elastic operators at LL, HL, LH and HH for each design and mesh. For each wind direction it uses the LL forces throughout, then the HH forces throughout. The 48 qualified designs and the two C005 controls give 400 groups of four eigenproblems. Each group uses the same physical coordinates at all four settings. The work matrix uses the exact integral of the products of the derivatives of cubic Hermite shape functions. A separate quadrature calculation evaluates the same integral. Transferring the first mode from HL to LH and from LH to HL gives two trial quotients.

```matlab
trial = run_reproduction('trial-mode',fullfile(out,'modes'));
```

```text
python -B code/independent/mode_bound.py --output ../work/fields
python -B code/independent/mode_comparison.py --output ../work/fields
```

The first program forms the bound with rational arithmetic on the interval endpoints in `common_factors.csv`. The controls in `mode_controls.csv` use a scalar example and two symmetric matrices. An alternative input directory containing the factors can be passed with `--input`. The second program uses the supplied `mode_bounds.csv` and `trial_modes.csv` in `results/mechanics/common_restraint`. To use fresh results, pass the two filenames with full paths via `--bounds` and `--modes`. The trial mode file is written to the MATLAB output directory for the call above.

The columns LL, HL, LH and HH in the bound table contain midpoints of brackets from the stability functions. The same columns in the trial mode table contain the Hermite estimates. Each bound is a percentage of the correct critical factor. The lower and upper columns enclose the effect of the reported bracket widths. A transfer from HL to LH evaluates the HL mode in the LH stiffness matrix and compares the result with the lowest LH factor at the same forces. The comparison table distinguishes the lower bound for this transfer from the excess in the actual trial quotient. The absolute difference between the two relative excesses is `TransferAsymmetry_pp`. Columns ending in `_pp` measure differences in percentage points. The two meshes and two force choices describe the same physical designs.

## Catalogue transitions and the response tolerance

The 80 selected designs in `vendor/Code_and_Data/research/data/derived/selected_designs` use the original rotational restraints. The selection is based on three starts with up to 192 evaluations per start at five degree intervals. The final response grid has one degree spacing. This set uses a response tolerance of 0.0001. The separate set of 48 common designs uses 0.000001 and also checks stability over continuous directions.

The following commands recompute the 80 fixed section vectors and the three searches for the design affected by the change of response tolerance. Use the repository root as the MATLAB working directory, as in the first example. The campaigns take longer than the arithmetic comparisons.

```matlab
sweep = fullfile(fileparts(root),'work','catalogue');
run_reproduction('catalogue-designs',sweep);
addpath(fullfile(root,'code','mechanics'),fullfile(root,'code','independent'));
tolerance_sensitivity(root,sweep);
```

The next programs operate on the supplied tables in `results/catalogue_designs` and the model data. To process the two regenerated CSV files instead, add `--input ../work/catalogue` to the command for `tolerance_support.py`. The catalogue lower bounds, including their relaxation tolerance, stay fixed. The response tolerance changes the set of candidate upper designs. At a stricter tolerance, a design excluded on slenderness can reenter once the slenderness target rises sufficiently.

```text
python -B code/independent/tolerance_support.py --output ../work/transitions
python -B code/independent/family_comparison.py --output ../work/families
```

The transition table records the first loss of support for a one percent advantage at fixed upper mass. The reentry table separates a change of upper design from a drop in the competing lower bound. The family tables evaluate the same fitted predictions against the masses passing each tolerance at the initial target. The `_pp` suffix denotes percentage points.

## Structural calculations

Use the same initial MATLAB commands to set `root` and `out`. These campaigns can be run separately.

```matlab
run_reproduction('mass',fullfile(out,'sizing'));
run_reproduction('physical-springs',fullfile(out,'springs'));
run_reproduction('biaxial',fullfile(out,'grid'));
run_reproduction('directions',fullfile(out,'sectors'));
run_reproduction('refined-envelopes',fullfile(out,'sampling'));
```

The mass search uses two deterministic starts and 32 new evaluations per start. The full spring sweep includes the base matrix and selected angular and mesh comparisons. The biaxial run includes modal paths and the selected diagnostic states. The direction and fine sampling campaigns refer to the fixed designs selected by the archive map. The direction calculation separates load rows before subdividing angular sectors. The final sampling calculation holds all section vectors fixed.

The MATLAB entry writes the run information into the designated output folder. Full structural campaigns also use context specific local results. Source, settings and input identities control reuse. Use a separate writable copy when changing the model. The initialization seed for the mass workflow is 20261015. The fatigue partition test uses the Twister generator with seed 73519.

## Spring comparisons

The command below uses the physical spring records in the selected archive.

```text
python -B code/independent/spring_comparisons.py --output ../work/spring_pairs
```

For a fresh calculation, add `--input` followed by the directory containing the new `states.csv` file from the physical spring campaign. The program reads the 552 states in the regular grid. The equilibrium field at each end of the stiffness path also supplies the corresponding fixed field there. Each response uses the upper endpoint of its critical factor bracket. The three tables contain 24 endpoint decompositions, 264 comparisons between equilibrium and fixed forces, and 300 comparisons between layouts at the same angle. In the decomposition, the additive residual equals the sum of the two mean contributions minus the total logarithmic change.

## Independent comparisons

```matlab
addpath(fullfile(root,'code','independent'));
addpath(fullfile(root,'checks','numerical_checks'));
audit_formal_mass_records([],fullfile(out,'mass_records'));
audit_full_witness_sampling(root,[],fullfile(out,'fine_records'));
check_continuous_stability(fullfile(out,'continuous'));
check_force_identity(fullfile(out,'identity'));
check_sector_algorithm(fullfile(out,'extrema'));
```

The first two functions read the native design and fatigue arrays. The following Python programs use the model data, the saved positive factors and the translations at common nodes. To reconstruct all intervals independently, pass the full path of the MATLAB `mass_records` output directory to `code/independent/aggregate_formal_mass.py` with `--input` and supply a separate `--output` directory.

```text
python -B code/independent/check_mass_geometry.py --output ../work/spans
python -B code/independent/catalogue_integer.py --output ../work/integer
python -B code/independent/range_inputs.py --output ../work/moments
python -B code/independent/audit_local_axes.py --output ../work/axes
python -B code/independent/verify_beams.py --output ../work/beams
python -B code/independent/verify_towers.py --output ../work/towers
python -B checks/numerical_checks/audit_directional_coverage.py --output ../work/directions
python -B checks/numerical_checks/audit_directional_mesh_coverage.py --output ../work/meshes
python -B checks/numerical_checks/summarize_full_witness_sampling.py --output ../work/damage
python -B vendor/Code_and_Data/research/code/replay_frozen_prediction.py --data-root inputs/inherited_prediction --output-dir ../work/prediction
```

The integer membership calculation squares the slenderness inequality using a common integer coordinate scale and the circular tube identity for the squared radius of gyration. It compares section eligibility at the relaxed threshold, the qualification threshold and zero tolerance. All comparisons use the supplied decimal coordinates. The mass reconstruction uses 54 significant digits in the intermediate calculations. The same program ranks all 969 triples of panel counts within each of eight blocks.

The moment extraction reads the two original 128 by 128 matrices without spreadsheet software. Counts are summed over the mean axis at each positive range. Keep the fractional cycle weights. The channel summaries and the 174 range bins are in `results/moment_spectra`. The master moment in the My channel rotates in the horizontal plane with the wind direction. The Mz torque retains its vertical orientation.

Use a separate writable copy of the complete repository for catalogue calculations. Set the working directory to `vendor/Code_and_Data/catalogue/bounds` in both MATLAB and the command shell. First run `python -B run_bounds_python.py`, call `run_bounds_matlab` in MATLAB and run `python -B verify_independent_outputs.py`. Next run `python -B enumerate_catalogue_events.py`, call `run_catalogue_events_matlab` in MATLAB and run `python -B verify_catalogue_event_outputs.py`. The programs enumerate all eligibility changes for 80 layouts in 40 pairs using rational bounds in Python and an independent floating point calculation in MATLAB.

For the decomposition of the 80 lower bounds, set the MATLAB working directory to `vendor/Code_and_Data/research/engine/analysis/code` in a working copy and call `reference_bound_decomposition`. It writes member, group and layout contributions. The function `reference_run_gravity_envelopes` evaluates the axial and transverse components of distributed weight in twelve fixed designs. Its four loading combinations retain the same sections and master loads. Results of these two functions are written under the adjacent `results` directory. Return to the repository root before using the main entry.

## Editable artwork

Use Microsoft PowerPoint on Windows to edit and export the native shapes, text and equations. The workflow is in `Figure_Source_Code/figures/F01_workflow/F01_workflow.pptx`. The graphical abstract and the separate diagrams for Figs. S2(a), S8(c), S9(a), S10(c) and S11(a) are in `Figure_Source_Code/PowerPoint`.

### MATLAB sources for Figs. 2–5 and S1–S15

The file `Figure_Source_Code/figure_index.json` identifies the native assets and their plotting programs. To export the 19 MATLAB plots and the PowerPoint workflow, run the following command in MATLAB at the repository root.

```matlab
run_reproduction('figures',fullfile(fileparts(pwd),'work','native'));
```

Generate PDF, EMF and SVG files from these exports with Python and the pypdf and lxml packages listed above.

```text
python -B Figure_Source_Code/export_exchange_vectors.py --input ../work/native --output ../work/vector
```

To rebuild MATLAB figures from the full-precision plotting arrays, run the following commands in a separate working copy. Each drawing function writes to its own source folder.

```matlab
start = pwd;
cd('Figure_Source_Code');
rebuild_figures;
cd(start);
```

The batlow and vik colour tables use the MIT licence in `Figure_Source_Code/code/figures/colormaps/cmcrameri_LICENSE.txt`.

### Figure 6 and supplementary vector layouts

Use Python 3.12 with assertions enabled. These commands use the reconstructed tables from the first section. Figure 6 uses Times New Roman on Windows. Pass `--regular` and `--bold` with two TrueType font paths to specify a different pair. Without these fonts the script uses Vera from ReportLab.

```text
python -m pip install reportlab==4.4.10 pymupdf==2.2
python -B extended/response_plot.py ../recheck/Figures/Figure_6.pdf --mechanics ../recheck/mechanics --bounds ../recheck/comparisons/bound_comparison.csv
python -B extended/refine_supplementary.py --out ../recheck/Supplementary_Figures
python -B extended/make_vectors.py --root ../recheck --out ../recheck/vectors
```

The 15 PDF files in `extended/PDF_inputs` are fixed vector exports for layout processing. The script checks their SHA-256 digests because text placement depends on the original PDF streams. It adjusts Figs. S2, S5 and S13–S15, copies the other ten unchanged and checks all 52 panel labels. The final command creates SVG and EMF files for Fig. 6 and the five adjusted supplementary figures. The filenames follow the article numbering.


## Independent B33 comparison for four selected towers

The `extended/independent_towers` directory contains four equilibrium settings for each of D02 with six panels and X3 bracing, D03 with four panels and X3 bracing, and V03 with four panels and either layout. The first letter of LL, HL, LH or HH denotes axis 2 and the second denotes axis 3. The low and high stiffnesses are 2500 and 25000 kN m/rad. Each case uses LC3 at 30 degrees and eight elements per physical span. These cases were selected after the original calculations.

From the data archive root use the following PowerShell commands to reconstruct the comparison tables with the stored signed roots and displacements. Use a new working directory outside the archive. This step requires Python 3.10 or later with its standard library.

```powershell
$root = (Get-Location).Path
$code = Join-Path $root 'extended/independent_towers'
$work = Join-Path (Split-Path $root -Parent) 'tower_comparison'
python -B "$code/compare_towers.py" --root "$root" --work "$work" --tables-only
```

For a fresh calculation set `root` to the absolute path of the data archive and `work` to a new directory outside it. Run the following in MATLAB R2024b.

```matlab
addpath(fullfile(root,'extended','independent_towers'));
make_tower_decks(root,work);
reference_modes(root,work);
```

The generator imports the selected sections, coordinates, local axes, material constants and load rows. Abaqus B33 beams share translations at the joints. Where a connection allows relative rotation, the input defines a duplicate beam end and projects its rotation relative to the joint onto each local bending axis. Separate SPRING1 elements act on these projections in N mm/rad. A tied torsional rotation is enforced by an equation. The analysis scales distributed gravity and the external master-node resultant in the same linear perturbation step. Each job uses Abaqus/Standard 2025 subspace iteration with 16 requested eigenvalues, 44 vectors and at most 130 iterations.

With `$root` and `$code` as above, point `$work` at the same directory used for the new MATLAB outputs. Run in PowerShell with Abaqus on the command path.

```powershell
Push-Location -LiteralPath $work
try {
    foreach ($entry in (Import-Csv -LiteralPath 'input_manifest.csv')) {
        abaqus "job=$($entry.Job)" cpus=2 interactive
    }
    abaqus python "$code/compare_towers.py" --root "$root" --work "$work"
} finally {
    Pop-Location
}
```

The script reads the final converged eigenvalues from the message file, compares them against the data file and pairs the lowest positive value in the returned spectrum with its ODB frame. The stability-function reference factor is the midpoint of the corresponding equilibrium bracket in `results/mechanics/common_restraint/common_factors.csv`. For the reference displacement vector, `reference_modes.m` evaluates the augmented stiffness matrix at the lower bracket endpoint multiplied by 1 − 10⁻⁸, scales it by its zero-load diagonal and takes its eigenvector nearest zero. The modal assurance criterion is the squared inner product of the two translation vectors divided by the product of their squared norms. Each vector stacks the three translations at all common nodes, with equal weight per node and no duplicate ends, spring coordinates or rotations.

The input manifest identifies model settings and deck digests. The files `roots.csv`, `b33_modes.csv` and `reference_modes.csv` retain the signed eigenvalues and two sets of translations. In `factors.csv` a relative difference is 100 times the ratio of the Abaqus factor to the reference factor minus 100. In `contrasts.csv`, each change is relative to its starting value, the product error is 100 times [HL × LH/(LL × HH) − 1] and C23 is the natural logarithm of HH × LL/(HL × LH). The last column gives the Abaqus result minus the reference result in percentage points for changes and prediction errors and in dimensionless units for C23.

The file `mixed_modes.csv` compares the two separately equilibrated mixed settings within each solver. It gives the critical factor change 100 × (LH/HL − 1) and the translation MAC between HL and LH. The columns of `factors.csv` instead compare the two solvers at one setting. Neither calculation fixes the axial forces when changing spring settings.

## Modal interpolation and reduced subspaces

Run MATLAB R2024b from the package root. Write the output to a new folder outside the package.

```matlab
root = pwd;
addpath(fullfile(root,'extended','modal_study'));
modal_study(fullfile(fileparts(root),'modal_output'));
```

The four cases use the section assignments selected for the main comparison, eight subsegments per member and load case 3 at 30 degrees. The signed subsegment forces are obtained from the LL equilibrium solution and held fixed throughout. The two rotational stiffnesses in MN m/rad are 2.5 + 22.5t and 25 - 22.5t. Thus t = 0, 0.5 and 1 denote LH, M and HL. All factors and errors in this folder use the cubic Hermite Ritz formulation. The reference at each setting is the lowest positive factor in the full constrained Ritz space.

* `states.csv` gives the two lowest positive factors, their relative gap in percent and the distribution of the first mode's material bending energy. M2Pct and M3Pct use the local bending axes. DominantPct is the share of the leading physical member. SpringToBendingPct is spring energy divided by total material bending energy, multiplied by 100.
* `member_energy.csv` resolves each state by member. BendingPct is the sum of the M2 and M3 contributions, both normalised by total material bending energy. SignedGeoPct uses the signed sum of geometric work over all members as the denominator.
* `centerlines.csv` gives undeformed coordinates in metres and translational mode components sampled at 33 equally spaced stations from end I to end J of every physical member. Station is fractional length. Each mode is divided by its largest sampled translation magnitude over the tower. Multiply UX, UY and UZ by a common display amplitude in metres before adding them to the coordinates. The sign of the mode is arbitrary.
* `path.csv` samples t in steps of 0.05. BoundPct is 100 times the ratio of the full Ritz factor to the linearly interpolated endpoint factors, minus 100. LHtrial and HLtrial are Rayleigh quotients of the respective endpoint modes. TwoModeFactor uses the span of those modes. ThreeModeFactor also includes the first mode at M. Both factors are obtained from the projected elastic and geometric matrices. Errors are 100 times the difference from the full factor divided by the full factor.
* `summary.csv` compares the endpoints, M and the strongest bound. EndpointDifferencePct is 100(LH/HL - 1). MAC values use translational inner products integrated along members by four-point Gauss quadrature. MidFromHLerrorPct and MidFromLHerrorPct evaluate each endpoint mode at M. MaxGridTwoErrorPct covers all 21 points. The Test columns omit the two endpoints and M in both subspaces, leaving 18 common test points per tower. LargestResidual uses the norm of the first eigenpair residual divided by the sum of the norms of the two sides of the unscaled eigenproblem.

For the strongest bound, let A and B be the HL and LH elastic matrices divided by their own lowest positive Ritz factors. Bisect the interval from 0 to 1 for 21 steps. If the first mode at the current interpolation point has a positive quadratic form under A - B, advance the left endpoint. Otherwise decrease the right endpoint. The sign is the sign of a supporting slope in the normalised interpolation weight. TL and TU give the final t bracket. OptimalT gives the best sampled t and OptimalLowerPct the associated lower estimate. For an independent upper estimate, orient the final two bracketing modes to have nonnegative mutual geometric work and find a convex combination with zero quadratic form under A - B. CommonUpperPct is the larger of its two normalised endpoint quotients, less unity and expressed in percent. These estimates are subject to numerical eigenvalue and rounding errors.

## Member scales, force redistribution and work quotients

For the stiffness comparison in Section 3.1 run the following from the archive root.

```text
python -B extended/stiffness_scale/brace_scale.py --output ../recheck/brace_scale.csv
```

This command joins the physical brace spans, the selected group sections and the catalogue on case, group and section. It computes EI divided by span in MN m/rad for each brace. The comparison with 2.5 and 25 uses open endpoints.

For the work test in Section 5.3 and Table S23, run the following command on the supplied fields with Python 3.10 or later.

```text
python -B extended/work_projection/analyse.py extended/work_projection ../recheck/work
```

The two output tables are `screen.csv` and `layout.csv`. The analysis also uses the 72 intermediate points from `extended/modal_study/path.csv`. It restricts the equilibrium contrast table to 30 and 60 degrees at eight subdivisions, excluding the derived directional minimum. Each of 96 design and direction pairs contributes two steps from LL and two more leading to HH. The work tests cover the first two steps only. The two letter codes distinguish the stiffness of axis 2 followed by that of axis 3.

To recalculate the inputs in MATLAB R2024b, use the commands below. Run the preceding Python command again with `../work_fields` as its first argument and a new output folder.

```matlab
root = pwd;
addpath(fullfile(root,'extended','work_projection'));
out = fullfile(fileparts(root),'work_fields');
force_work(root,out);
modal_work(root,out);
refine_mode(root,out);
```

* `work.csv` uses the first LL Ritz mode. The increments in elastic energy and geometric work use their respective LL values on this mode as denominators. UpperChangePct is the change of the quotient relative to RitzLL. For comparison against the stability functions the analysis first recovers the absolute quotient.
* `readapted.csv` uses the first mode for HL or LH at LL forces. FixedGainPct is the relative gain of the fixed-force Ritz factor over RitzLL. GeometricPct is the change in geometric work on that mode divided by its initial geometric work, in percent. UpperFactor is RitzFixed divided by (1 + GeometricPct/100). MAC uses the integrated translations of the LL and fixed-force modes.
* Both quotients are compared with the LL lower bracket endpoint in `results/mechanics/common_restraint/common_factors.csv`. A value of one in LLModeBelow or FixedModeBelow establishes a decrease by that trial field. Zero leaves the sign unresolved. Decrease uses the independently calculated equilibrium factors. The excess column is relative to the target equilibrium factor.
* `members.csv` and `readapted_members.csv` resolve these contributions in the four towers of Tables S22–S24. Classes 1, 2 and 3 denote legs, braces and crossbars. Axial force in kN is positive in compression. MeanDeltaP_kN is the change averaged over the member. WorkPct uses the individual subsegment forces and the integrals of squared transverse slopes. Its denominator is total signed geometric work on that field at LL forces. BendingPct refers to all material bending energy in the tower.
* `refined.csv` retains the original eight-subsegment force distributions at both LL and HL in the six-panel V04 X3 case at 60 degrees. It varies the number of cubic Hermite subsegments per span. Each new subsegment carries the two parent values in the two respective work integrals. The additional calculations use the same force distributions as the original eight-subsegment test.

## Figure 7 and graphical abstract

The editable sources are [Figure 7](Figure_Source_Code/PowerPoint/Figure_7.pptx) and the [graphical abstract](Figure_Source_Code/PowerPoint/Graphical_Abstract.pptx). To reconstruct both slides and PDFs and the Figure 7 EMF, create a new output folder and run the commands below with Microsoft PowerPoint for Windows and Python with pywin32. The PowerPoint output filename must be unused.

```text
python -B extended/work_projection/figure7.py extended/modal_study ../recheck/Figure_7.pptx
python -B extended/work_projection/graphical_abstract.py extended/modal_study ../recheck/Graphical_Abstract.pptx
```

The three views use a common orthographic projection of the member centrelines in `centerlines.csv` with a display amplitude of 7 m. The orange member has the greatest fraction of material bending energy in `states.csv`. Panel (d) uses the same table. Panel (e) compares the tower with the isolated column at 21 stiffness settings in [brace_path.csv](extended/mechanical_controls/brace_path.csv). Panel (f) includes all 21 points of `path.csv`, including the three basis settings. The error summaries in Table S24 exclude these three settings.

## Biaxial response, work quotients and modal sampling

Run the following command from the data package root with Python 3.10 or later. It uses the standard library and writes three sets of observations and summaries.

```text
python -B extended/comparisons/compare.py ../recheck/comparisons
```

* `biaxial.csv` compares HH at equilibrium with two scalar estimates and a fresh HH eigenvalue solution at LL forces. The product estimate is HL × LH / LL and the additive estimate is HL + LH − LL. The 96 pairs use eight subsegments, LC3 and angles of 30° and 60°.
* `work.csv` compares the first-order expression and the full quotient for the same mode at the target stiffness and LL forces. DeltaG is the fractional change in geometric work. BelowLL and BelowTarget use the lower endpoints of the equilibrium brackets. A value below the target lower endpoint rules out an upper bound.
* `paths.csv` uses the eight-subsegment Ritz model at fixed LL forces for LC3 at 30°. The path runs from LH to HL. Two uses both endpoints. Quarter, Midpoint and ThreeQuarter add one mode at 0.25, 0.50 and 0.75, respectively. Five uses all five modes. In `paths_summary.csv`, the Midpoint grid excludes 0, 0.5 and 1 (72 points). The Common grid also excludes 0.25 and 0.75 (64 points). Chord interpolates the adjacent sampled factors. Quadratic fits the endpoint and midpoint factors. Minimax is the harmonic mean of the chord and Ritz bounds. The two error bounds apply to the discrete model and can be evaluated without the reference factor at the query point.

ErrorPct columns report 100 times the signed difference divided by the reference factor. Summaries use absolute errors. Above5Pct counts observed errors above 5%. BoundAtMost5Pct counts cases with an error bound at or below 5%. Blank cells indicate inapplicable quantities.

To recompute `anchor_factors.csv` in MATLAB R2024b, use the same package root and run

```matlab
addpath(fullfile(pwd,'extended','comparisons'))
compare_anchors(fullfile(fileparts(pwd),'recheck','anchors'))
```

Then append `--anchors ../recheck/anchors/anchor_factors.csv` to the Python command. The MATLAB calculation checks the five sampled factors and the three-mode midpoint results against `extended/modal_study/path.csv` and solves the projected problems for all 21 settings per tower.

For the bounds over the full parameter interval, run

```text
python -B extended/comparisons/path_envelope.py ../recheck/comparisons
```

This command accepts the same `--anchors` option. For each fixed basis, it uses only the 21 reduced factors. At a basis sample the reduced and full Ritz factors coincide, so consecutive basis samples define the lower chord. The reduced factor is concave. Extending the secants from the adjacent grid cells into the current cell gives upper bounds. The smaller extension defines the upper envelope, with one extension at each end of the path. The ratio of the envelope to the chord is monotone or constant on each affine piece. The calculation tests the cell endpoints and any interior intersection of the extensions. Each row of `path_envelope.csv` reports the largest error bounds in one cell. EnvelopePeakT locates the maximum of the bound. Take the maximum over all 20 cells for a tower and basis to recover the path bound. The calculation assumes fixed forces and the same finite Ritz space throughout. The bounds concern approximation error in that model and are evaluated in floating-point arithmetic.

## Comparing a mode before and after a change of restraint

Run these commands from the package root.

```text
python -B extended/comparisons/mode_change.py --output ../recheck/comparisons
python -B extended/comparisons/stress_bounds.py ../recheck/comparisons
```

The mode calculation joins the two fixed-force mode calculations and the equilibrium signs by design, direction and target. `mode_change.csv` gives all 192 steps from LL. Both fixed-force gains use the LL Ritz factor as denominator. Work changes use the original geometric work of each trial field. `mode_change_summary.csv` groups the 77 equilibrium decreases by layout. MAC compares translations integrated over member spans. PP denotes percentage points.

The stress calculation reads the 144 scenario records in `results/mass_sampling/full_witness_sampling`. For each row, `stress_bounds.csv` brackets the maximum Miner sum when all nominal stress ranges increase by 1% and counts and sections stay fixed. The continuous two-slope curve gives multipliers of 1.01 cubed and 1.01 to the fifth power. The stress multiplier in Eq. (S55) is the product 1.10 × 1.15 × 1.00. The sensitivity test is applied separately.

## Governing loads and candidate directions

From the package root in MATLAB R2024b, select an output directory outside the package and run

```matlab
out = fullfile(fileparts(pwd),'recheck','sectors');
addpath(fullfile(pwd,'extended','controls'))
refine_controls(pwd,out)
```

The calculation reads the eight-subsegment polygon results. Each of 16 tower and stiffness combinations uses 14 distinct load vectors over the full circle. The initial lower and upper endpoints include an outward relative allowance of 1e-7. In each of six refinements the midpoint search uses a relative tolerance of 1e-8. The exclusion test uses the current upper bound times 1 + 1e-7. Bisection over the retained triangles uses a relative stopping width of 1e-7.

To assemble the three summary tables from the supplied sector files, run

```text
python -B extended/controls/summarise_controls.py extended/controls ../recheck/controls
```

For the MATLAB results replace the first directory argument with `../recheck/sectors`. The sector tables retain all candidate arcs. The column UpperAngle_deg identifies a direction tested for the upper bound. The script verifies that the four quadrants repeat before folding angles modulo 90° in `critical_sectors.csv`. Row 3 represents rows 3 and 5. The files `envelope_changes.csv` and `product_errors.csv` propagate the factor brackets into percentage changes and signed product errors.


## Endpoint equilibrium and member calculations

For Eq. (22) and Table S27, use [equilibrium_bounds.m](extended/equilibrium/equilibrium_bounds.m). Each of the two meshes has 96 independently equilibrated pairs. In each row the midpoint lower bound in percent is 100 times twice AuxiliaryFactor divided by the sum of LH and HL, minus 100. The file [minimax.csv](extended/equilibrium/minimax.csv) compares the optimised lower estimate with a feasible trial field for V03 with chevron bracing at 30°. Intermediate weights specify auxiliary matrices. The fixed-force path calculations for Eqs. (23) and (24) use a different construction.

For the paired rankings, Fig. 7e and Table S28, use [controls.py](extended/mechanical_controls/controls.py). A state labelled LL or HH in the fixed-force comparison identifies the source of the axial forces. The mixed spring settings are LH and HL throughout. For the isolated brace the input force is the mean of the eight subsegment forces at LL. The nominal axial yield scale includes proportional scaling of self-weight.

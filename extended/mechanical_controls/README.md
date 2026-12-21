# Mixed-axis comparisons, isolated brace and nominal yield scale

Run the following command from the repository root using Python 3.12 and its standard library. Supply a fresh output directory.

```text
python -B extended/mechanical_controls/controls.py ../mechanical_controls
```

The program reads the archived LC3 results, solves the isolated-column characteristic equation and writes six tables. The repository [README](../../README.md) describes how to regenerate the source tower solutions. The L and H rotational stiffnesses are 2.5 and 25 MN·m/rad. In each pair, the first letter denotes local axis 2 and the second denotes local axis 3.

## Ordering of the two mixed settings

[order.csv](order.csv) gives one row per chevron design, direction and mesh. Each mesh covers the same 24 section assignments at 30° and 60°. LL and HH denote **fixed axial forces** taken from the corresponding state. Eq denotes equilibrium forces computed separately at LH and HL. The spring pairs being compared are always LH and HL.

The source [factor intervals](../../results/mechanics/common_restraint/common_factors.csv) have positive endpoints. The signed gap in percent is `100 (αLH / αHL − 1)`. Its lower endpoint uses the lower LH factor and upper HL factor. Its upper endpoint uses the upper LH factor and lower HL factor. All ratio comparisons use exact rational arithmetic on the stored decimal values. The exported endpoints round outwards to twelve decimal places. An interval containing zero leaves the order unresolved and stops the calculation. A reversal flag of 1 means that the equilibrium gap and the corresponding fixed-force gap have opposite signs.

[order_summary.csv](order_summary.csv) counts each design and direction once per mesh. The reversal sets must agree across both fixed fields and both meshes. The upper bound on the absolute fixed-force gap covers both fields. The equilibrium range uses the extreme absolute interval endpoints. The median uses the absolute midpoints of the equilibrium gap intervals.

## Isolated circular brace and assembled tower

[brace_input.csv](brace_input.csv) gives the geometry and LL mean compression of member 73 in V03_N04_T4 at 30° with eight segments per member. The isolated member is straight and prismatic. Both ends have zero transverse displacement and identical rotational springs connected to fixed supports in each bending plane. The compressive force is uniform and equal to the mean over the eight tower segments. Young's modulus is 206 GPa.

For span ℓ, flexural rigidity EI and end stiffness k, the first symmetric root satisfies

```text
z cos(z/2) + (k ℓ / EI) sin(z/2) = 0,    π < z < 2π
α = z² EI / (ℓ² P)
```

The calculation uses metres, kN and radians. The circular section has equal second moments about the two bending axes. The smaller spring stiffness sets the lower of the two planar factors. The first roots coincide at equal stiffness.

[brace_path.csv](brace_path.csv) compares this factor with the [full tower Ritz solution](../modal_study/path.csv) on the same 21-point stiffness grid at fixed LL forces. The path runs from LH at t = 0 to HL at t = 1. The spring stiffnesses vary linearly. For each model the common-field lower bound in percent is `100 {α(t) / [(1 − t) α(0) + t α(1)] − 1}`.

[brace_energy.csv](brace_energy.csv) uses the [tower energy distribution](../modal_study/member_energy.csv) at the two endpoints and midpoint M. The percentages for member 73, all legs and bending about axis 2 throughout the tower share the same denominator, the total material bending energy. Spring energy is excluded. The axis-2 share overlaps the member and leg shares. The last column gives `100 (BarFactor / TowerFactor − 1)`.

## Axial stress scale

[yield_scale.csv](yield_scale.csv) gives the member with the smallest `fy A / |P|` for each of four towers under LC3 at 30°, with LL equilibrium forces and eight segments per member. Class 1 denotes a leg. Positive P denotes compression. The elastic factor is the midpoint of the corresponding stability-function interval.

The program joins [member forces](../work_projection/members.csv) to [physical members](../../inputs/mass/physical_members.csv) by case and member number. Each group takes its CommonID from the [section assignments](../../results/mass_analysis/section_vectors.csv), cross-checked against the [qualified designs](../../results/mass_analysis/qualified_designs.csv). Section area, second moment and nominal yield strength come from the [catalogue](../../inputs/mass/catalogue.csv). The axial stress in MPa is `1000 |P| / A` for mean axial force in kN and area in mm².

With the entire first-order load vector scaled proportionally, including self-weight, this ratio gives the multiplier at which the largest mean axial stress relative to nominal yield strength reaches unity. Local axial variations and bending can cause earlier first yield. The multiplier describes a stress scale on the elastic loading path and does not predict collapse.

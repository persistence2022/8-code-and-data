# Common displacement fields at separately equilibrated endpoints

## Reproduce the calculation

Open MATLAB R2024b at the repository root (`Data and Code`). Choose a new sibling directory for the results.

```matlab
root = pwd;
addpath(fullfile(root,'extended','equilibrium'));
out = fullfile(fileparts(root),'equilibrium_results');
equilibrium_bounds(out);
```

The solver uses the bundled mechanics library, the 48 design files in `inputs/mass` and their common section assignments in the mass campaign. The comparison factors come from [common_factors.csv](../../results/mechanics/common_restraint/common_factors.csv). The solver obtains the new Ritz factors directly from the model inputs.

## Endpoint and auxiliary calculations

Each case uses LC3 at 30° and 60°. The two letters in LH or HL refer to local axes 2 and 3. L and H denote 2.5 and 25 MN m/rad. For each endpoint, the program solves static equilibrium, recovers the signed axial force in every subsegment and constructs the geometric work matrix `G`. Compression contributes positive work. Both endpoints retain the same internal spring rotations in a common cubic Hermite space. The output files [paired_n4.csv](paired_n4.csv) and [paired_n8.csv](paired_n8.csv) use four and eight subsegments per physical member, respectively. Each contains 96 rows.

For weight `t` on HL, the symmetric matrix pair is

```text
K(t) = (1-t) K_LH + t K_HL
B(t) = (1-t) LH G_LH + t HL G_HL.
```

Here `LH` and `HL` are the first positive Ritz factors at the independently equilibrated endpoints. Denote the first positive factor of the pair `K(t), B(t)` by `rho(t)`. The quantity `100*(rho(t)-1)` bounds from below the larger relative percentage error for any one displacement with positive geometric work at both endpoints. Intermediate weights define an auxiliary problem. Physical equilibrium is imposed at the two endpoints.

| Column | Definition |
| --- | --- |
| CaseID, Segments, LoadCase, AngleDeg | Design, subsegments per member, load row and wind direction in degrees. T1 denotes X3 bracing and T4 denotes chevron bracing. |
| LH, HL | First positive Ritz factors. |
| WorkHLonLH, WorkLHonHL | Work of the first mode of the second named state under the forces of the first, divided by its work under its own forces. For example, WorkHLonLH uses the LH mode and HL forces. |
| AuxiliaryFactor | First factor at equal spring stiffnesses with the auxiliary force field `(LH P_LH + HL P_HL)/(LH+HL)`. This factor equals `rho(0.5)*(LH+HL)/2`. |
| LowerPct | Midpoint lower bound `100*(2*AuxiliaryFactor/(LH+HL)-1)`. |
| StabilityLH, StabilityHL | Midpoints of the corresponding stability-function brackets with each end state in equilibrium. |
| DifferenceLHPct, DifferenceHLPct | Signed differences `100*(Ritz/Stability-1)` at the two endpoints. |

The solver computes the largest algebraic eigenvalue of the symmetric reciprocal problem after Cholesky factorisation of the elastic matrix. It checks a relative residual below 1e-7, verifies positive definiteness of the pencil at a factor 1e-7 below the candidate in relative terms and evaluates the cross-work ratios. These numerical tests use double precision.

## Maximum over the weight

For the four-panel V03 chevron tower with eight subsegments under LC3 at 30°, [minimax.csv](minimax.csv) gives the weight search and the associated trial-field result. At each bisection step the lowest mode `v` provides the sign of `v'*(K_HL - rho(t)*HL*G_HL)*v`. A positive sign eliminates smaller weights from the search for an improvement. A non-positive sign eliminates larger weights. `HLWeightLow` and `HLWeightHigh` give the final search interval after 24 steps.

`LowerPct` is the largest sampled value of `100*(rho(t)-1)`. A second bisection in the span of the two limiting modes balances the relative errors at LH and HL. `TrialUpperPct` is the larger of those two errors, expressed as a percentage. Both percentages are rounded to nine decimal places. The final digits of the estimates and the weight interval can vary with floating-point arithmetic.

## Summarise the results

Run these commands after the calculation. Each row of the displayed matrix gives the minimum, median and maximum lower bounds in percent and the number above 5%, first for chevron bracing and then for X3. The final scalar gives the maximum change in percentage points between the two meshes.

```matlab
fine = readtable(fullfile(out,'paired_n8.csv'),'TextType','string');
coarse = readtable(fullfile(out,'paired_n4.csv'),'TextType','string');
assert(isequal(fine.CaseID,coarse.CaseID) && isequal(fine.AngleDeg,coarse.AngleDeg))
for suffix = ["T4","T1"]
    y = fine.LowerPct(endsWith(fine.CaseID,suffix));
    disp([min(y) median(y) max(y) nnz(y>5)])
end
disp(max(abs(fine.LowerPct-coarse.LowerPct)))
```

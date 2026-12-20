function [active, audit] = lt_identify_active_reduced_dofs(Kr, cfg)







if size(Kr, 1) ~= size(Kr, 2) || isempty(Kr) || ~isreal(Kr)
    error('LatticeTowerOptimization:InvalidReducedStiffness', ...
        'The reduced stiffness matrix must be nonempty and square.');
end

rowMaximum = full(max(abs(Kr), [], 2));
if any(~isfinite(rowMaximum))
    error('LatticeTowerOptimization:InvalidReducedStiffness', ...
        'The reduced stiffness matrix contains a non-finite entry.');
end
maximumEntry = max(rowMaximum);
if ~isfinite(maximumEntry) || maximumEntry <= 0
    error('LatticeTowerOptimization:ZeroStiffnessModel', ...
        'The assembled structural stiffness matrix is zero or non-finite.');
end

if cfg.Analysis.ZeroStiffnessTolerance ~= 0
    error('LatticeTowerOptimization:InvalidZeroStiffnessTolerance', ...
        ['A nonzero relative stiffness cutoff is invalid for mixed ', ...
         'translation/rotation degrees of freedom.']);
end
threshold = 0;
active = rowMaximum > threshold;
if ~any(active)
    error('LatticeTowerOptimization:ZeroStiffnessModel', ...
        'No active reduced degree of freedom remains.');
end

diagonal = full(diag(Kr));
if any(~isfinite(diagonal(active))) || any(diagonal(active) <= 0)
    error('LatticeTowerOptimization:InvalidActiveStiffness', ...
        'An active reduced degree of freedom has non-positive stiffness.');
end

maximumDiagonal = max(abs(diagonal));
activeDiagonalRatio = abs(diagonal(active)) / maximumDiagonal;
if any(~active)
    maximumInactiveRowRatio = max(rowMaximum(~active)) / maximumEntry;
else
    maximumInactiveRowRatio = 0;
end

audit.ActiveReducedDofCount = nnz(active);
audit.InactiveReducedDofCount = nnz(~active);
audit.MaximumStiffnessEntry = maximumEntry;
audit.ZeroStiffnessThreshold = threshold;
audit.ZeroStiffnessRelativeTolerance = ...
    cfg.Analysis.ZeroStiffnessTolerance;
audit.MinimumActiveDiagonalRatio = min(activeDiagonalRatio);
audit.MaximumInactiveStiffnessRowRatio = maximumInactiveRowRatio;

end

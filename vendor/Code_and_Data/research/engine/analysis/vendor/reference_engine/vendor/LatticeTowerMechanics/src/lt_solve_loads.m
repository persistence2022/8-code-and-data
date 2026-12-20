function [fullDisplacements, audit] = lt_solve_loads(system, fullLoads, cfg)


reducedLoads = system.Constraint.C.' * fullLoads;
lengthScale=1;
if isfield(system,'CharacteristicLength_mm')
    lengthScale=system.CharacteristicLength_mm;
end
units=ones(size(reducedLoads,1),1);
rotational=mod(system.Constraint.IndependentDofs(:)-1,6)>=3;
units(rotational)=1/lengthScale;
loadScale=max(1,vecnorm(units.*reducedLoads,inf,1));
inactive = ~system.ActiveReducedDofs;
if any(abs(units(inactive).*reducedLoads(inactive,:))>1e-8*loadScale,'all')
    error('LatticeTowerOptimization:LoadedMechanism', ...
        'An applied load acts on a zero-stiffness degree of freedom.');
end
activeLoads = reducedLoads(system.ActiveReducedDofs, :);
activeUnits=units(system.ActiveReducedDofs);
scaled = lt_solve_scaled(system, system.ScalingMatrix * activeLoads);
activeDisplacements = system.ScalingMatrix * scaled;
refinements=0;
for refinement = 1:cfg.Analysis.MaximumIterativeRefinements
    residual = activeLoads - system.KActive * activeDisplacements;
    relative = vecnorm(activeUnits.*residual, inf, 1)./loadScale;
    if max(relative) <= cfg.Analysis.LinearSolveTolerance
        break;
    end
    correction = lt_solve_scaled(system, ...
        system.ScalingMatrix * residual);
    activeDisplacements = activeDisplacements + ...
        system.ScalingMatrix * correction;
    refinements=refinement;
end
residual=activeLoads-system.KActive*activeDisplacements;
relative=vecnorm(activeUnits.*residual,inf,1)./loadScale;
if any(~isfinite(activeDisplacements),'all') || any(~isfinite(relative))
    error('LatticeTowerOptimization:NonfiniteSolution','Non-finite linear solution.');
end
if max(relative)>cfg.Analysis.LinearSolveTolerance
    error('LatticeTowerMechanics:LinearSolveFailure', ...
        'Equivalent-force residual %.3e exceeds %.3e after %d refinements.', ...
        max(relative),cfg.Analysis.LinearSolveTolerance,refinements);
end
reducedDisplacements = zeros(size(system.Constraint.C, 2), ...
    size(fullLoads, 2));
reducedDisplacements(system.ActiveReducedDofs, :) = activeDisplacements;
fullDisplacements = system.Constraint.C * reducedDisplacements;
audit.MaximumRelativeResidual=max(relative);
audit.RelativeResidualByCombination=relative;
audit.IterativeRefinements=refinements;
audit.CharacteristicLength_mm=lengthScale;
audit.ResidualDefinition='inf norm after moment divided by characteristic length';

end

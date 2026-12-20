function system = lt_assemble_system(model, sections, sectionID, cfg)


nNode = size(model.Nodes, 1);
nElement = height(model.Elements);
nDof = 6 * nNode;
nEntry = 144 * nElement;
rowIndex = zeros(nEntry, 1);
columnIndex = zeros(nEntry, 1);
values = zeros(nEntry, 1);
fGravity = zeros(nDof, 1);
fGravityAxial = zeros(nDof,1);
fGravityTransverse = zeros(nDof,1);
[axialScale,transverseScale] = lt_gravity_scales(cfg.Load);
elementCache = cell(nElement, 1);

position = 0;
for elementID = 1:nElement
    nodeI = model.Elements.NodeI(elementID);
    nodeJ = model.Elements.NodeJ(elementID);
    group = model.Elements.GroupID(elementID);
    section = sections(sectionID(group), :);
    element = lt_frame3d_element(model.Nodes(nodeI, :), ...
        model.Nodes(nodeJ, :), section, cfg.Material, ...
        model.Release(elementID, :), cfg.Load);
    dofs = lt_element_dofs(nodeI, nodeJ);

    [localColumn, localRow] = meshgrid(dofs, dofs);
    target = position + (1:144);
    rowIndex(target) = localRow(:);
    columnIndex(target) = localColumn(:);
    values(target) = element.KGlobal(:);
    position = position + 144;
    fGravity(dofs) = fGravity(dofs) + element.FGravityGlobal;
    fGravityAxial(dofs) = fGravityAxial(dofs) + element.FGravityAxialGlobal;
    fGravityTransverse(dofs) = fGravityTransverse(dofs) + element.FGravityTransverseGlobal;

    element.Dofs = dofs;
    element.SectionID = sectionID(group);
    element.GroupID = group;
    elementCache{elementID} = element;
end

K = sparse(rowIndex, columnIndex, values, nDof, nDof);
K = 0.5 * (K + K.');

if isfield(model, 'Constraint')
    constraint = model.Constraint;
else
    constraint = lt_constraint_matrix(model);
end
Kr = constraint.C.' * K * constraint.C;
FrGravity = constraint.C.' * fGravity;

[activeReducedDofs, dofAudit] = ...
    lt_identify_active_reduced_dofs(Kr, cfg);

characteristicLength=max(1,norm(max(model.Nodes,[],1)-min(model.Nodes,[],1)));
loadUnits=ones(size(FrGravity));
loadUnits(mod(constraint.IndependentDofs(:)-1,6)>=3)=1/characteristicLength;
inactiveLoad = abs(loadUnits(~activeReducedDofs).*FrGravity(~activeReducedDofs));
if any(inactiveLoad > 1e-8 * max(1, norm(loadUnits.*FrGravity, inf)))
    error('LatticeTowerOptimization:LoadedMechanism', ...
        'Self-weight acts on a zero-stiffness degree of freedom.');
end

Kactive = Kr(activeReducedDofs, activeReducedDofs);
diagonalScale = 1 ./ sqrt(abs(diag(Kactive)));
scalingMatrix = spdiags(diagonalScale, 0, numel(diagonalScale), ...
    numel(diagonalScale));
Kscaled = scalingMatrix * Kactive * scalingMatrix;
[choleskyFactor, cholFlag] = chol(Kscaled);
if cholFlag ~= 0
    error('LatticeTowerOptimization:StructuralMechanism', ...
        ['The reduced stiffness matrix is not positive definite. Check ', ...
         'supports, rigid constraints, releases, and duplicate members.']);
end
conditionEstimate = condest(Kscaled);
if ~isfinite(conditionEstimate) || ...
        conditionEstimate > cfg.Analysis.MaximumConditionEstimate
    error('LatticeTowerOptimization:IllConditionedModel', ...
        'The reduced stiffness condition estimate is %.3e.', conditionEstimate);
end

system.K = K;
system.CharacteristicLength_mm = characteristicLength;
system.FGravity = fGravity;

system.FGravityAxial = fGravityAxial;
system.FGravityTransverse = fGravityTransverse;
system.GravityScales = [axialScale,transverseScale];
system.Constraint = constraint;
system.KReduced = Kr;
system.FGravityReduced = FrGravity;
system.ActiveReducedDofs = activeReducedDofs;
system.KActive = Kactive;
system.KScaled = Kscaled;



system.CholeskyFactor = choleskyFactor;
system.ScalingMatrix = scalingMatrix;
system.ConditionEstimate = conditionEstimate;
system.DofAudit = dofAudit;
system.ElementCache = elementCache;

end

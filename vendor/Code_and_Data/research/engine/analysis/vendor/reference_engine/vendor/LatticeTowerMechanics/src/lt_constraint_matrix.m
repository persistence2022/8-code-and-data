function constraint = lt_constraint_matrix(model)




nNode = size(model.Nodes, 1);
nDof = 6 * nNode;
fixedDofs = reshape((6 .* (model.BaseNodes(:) - 1) + (1:6)).', [], 1);
slaveDofs = reshape((6 .* (model.TopSlaveNodes(:) - 1) + (1:6)).', [], 1);

allDofs = (1:nDof).';
independentDofs = setdiff(allDofs, unique([fixedDofs; slaveDofs]), 'stable');
columnOfDof = zeros(nDof, 1);
columnOfDof(independentDofs) = 1:numel(independentDofs);

masterDofs = 6 * (model.MasterNode - 1) + (1:6);
if any(columnOfDof(masterDofs) == 0)
    error('LatticeTowerOptimization:InvalidMasterNode', ...
        'The transition master node must contain six independent DOFs.');
end

estimatedEntries = numel(independentDofs) + 18 * numel(model.TopSlaveNodes);
rowIndex = zeros(estimatedEntries, 1);
columnIndex = zeros(estimatedEntries, 1);
values = zeros(estimatedEntries, 1);
count = 0;

for dof = independentDofs.'
    count = count + 1;
    rowIndex(count) = dof;
    columnIndex(count) = columnOfDof(dof);
    values(count) = 1;
end

xMaster = model.Nodes(model.MasterNode, :).';
masterColumns = columnOfDof(masterDofs);
for slave = model.TopSlaveNodes(:).'
    r = model.Nodes(slave, :).' - xMaster;
    B = [eye(3), -lt_skew(r); zeros(3), eye(3)];
    slaveRows = 6 * (slave - 1) + (1:6);
    [localRow, localColumn, localValue] = find(B);
    nAdd = numel(localValue);
    target = count + (1:nAdd);
    rowIndex(target) = slaveRows(localRow);
    columnIndex(target) = masterColumns(localColumn);
    values(target) = localValue;
    count = count + nAdd;
end

C = sparse(rowIndex(1:count), columnIndex(1:count), values(1:count), ...
    nDof, numel(independentDofs));

constraint.C = C;
constraint.IndependentDofs = independentDofs;
constraint.FixedDofs = fixedDofs;
constraint.SlaveDofs = slaveDofs;
constraint.MasterDofs = masterDofs;

end


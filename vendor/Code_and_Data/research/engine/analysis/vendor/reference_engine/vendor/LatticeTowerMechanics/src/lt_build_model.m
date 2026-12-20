function model = lt_build_model(cfg)


g = cfg.Geometry;
[X, Y, Z, Nnode] = lt_legacy_coordinates(g.Db, g.Dt, g.Edge, ...
    g.Hwt, g.TransitionHeight, g.TotalHeight, g.Nseg, ...
    g.Xblade, g.Xgenerator, g.Topology);

if any([numel(X), numel(Y), numel(Z)] < Nnode)
    error('LatticeTowerOptimization:CoordinateGenerationFailure', ...
        'The coordinate generator returned incomplete arrays.');
end

topFirstNode = Nnode - 4;
list = lt_legacy_connectivity(X, Y, Z, topFirstNode, g.Nseg, ...
    g.Edge, 0, g.Topology);

if size(list, 2) < 5
    error('LatticeTowerOptimization:ConnectivityGenerationFailure', ...
        'The connectivity generator returned an invalid member list.');
end

physicalMask = abs(list(:, 1) - 0.4) > 1e-8;
physicalList = list(physicalMask, :);
if isempty(physicalList)
    error('LatticeTowerOptimization:EmptyModel', ...
        'No physical lattice members were generated.');
end

allCoordinates = [X(:), Y(:), Z(:)];
masterCandidates = find(abs(X) < 1e-7 & abs(Y) < 1e-7 ...
    & abs(Z - g.Hwt) < 1e-7);
if isempty(masterCandidates)
    error('LatticeTowerOptimization:MissingLoadMasterNode', ...
        'The transition-top master node was not generated.');
end
masterOriginal = masterCandidates(1);

referenced = unique(physicalList(:, 4:5));
activeOriginal = unique([referenced; masterOriginal]);
nodeMap = zeros(Nnode, 1);
nodeMap(activeOriginal) = 1:numel(activeOriginal);
nodes = allCoordinates(activeOriginal, :);

elementNodes = [nodeMap(physicalList(:, 4)), ...
    nodeMap(physicalList(:, 5))];
if any(elementNodes(:) == 0)
    error('LatticeTowerOptimization:NodeMappingFailure', ...
        'At least one physical element references an inactive node.');
end

canonicalPairs = sort(elementNodes, 2);
[~, uniquePairRows] = unique(canonicalPairs, 'rows', 'stable');
if numel(uniquePairRows) ~= size(elementNodes, 1)
    duplicateRows = setdiff((1:size(elementNodes, 1)).', uniquePairRows, ...
        'stable');
    error('LatticeTowerOptimization:DuplicateMember', ...
        ['The generated topology contains %d duplicate member(s); first ', ...
         'duplicate original element ID is %d.'], numel(duplicateRows), ...
        physicalList(duplicateRows(1), 2));
end

typeCode = physicalList(:, 1);
originalID = physicalList(:, 2);
nElement = size(elementNodes, 1);
lengths = vecnorm(nodes(elementNodes(:, 2), :) ...
    - nodes(elementNodes(:, 1), :), 2, 2);
if any(lengths <= 1e-6)
    error('LatticeTowerOptimization:ZeroLengthElement', ...
        'The generated model contains a zero-length member.');
end

panel = lt_assign_panels(nodes, elementNodes, typeCode, g.Nseg);
memberClass = zeros(nElement, 1);
memberClass(abs(typeCode - 0.3) < 1e-8) = 1;
memberClass(abs(typeCode - 0.1) < 1e-8) = 2;
memberClass(abs(typeCode - 0.2) < 1e-8 ...
    | abs(typeCode - 0.22) < 1e-8) = 3;
if any(memberClass == 0)
    error('LatticeTowerOptimization:UnknownMemberClass', ...
        'An unsupported physical member type was generated.');
end

rawGroup = (panel - 1) * 3 + memberClass;
[uniqueGroup, ~, groupID] = unique(rawGroup, 'sorted');
nGroup = numel(uniqueGroup);
groupPanel = floor((uniqueGroup - 1) / 3) + 1;
groupClass = mod(uniqueGroup - 1, 3) + 1;
classNames = {'leg', 'diagonal', 'crossbar'};
groupName = strings(nGroup, 1);
for group = 1:nGroup
    groupName(group) = sprintf('S%02d_%s', groupPanel(group), ...
        classNames{groupClass(group)});
end

releaseFull = lt_legacy_releases(list(:, 1), g.Topology);
release = releaseFull(physicalMask, :);
if strcmpi(cfg.Analysis.JointModel, 'rigid')

    release(:)=false;
elseif strcmpi(cfg.Analysis.JointModel, 'pinned-braces')
    braceMask = memberClass ~= 1;
    release(braceMask, [4:6, 10:12]) = true;
elseif ~strcmpi(cfg.Analysis.JointModel, 'legacy-partial')
    error('LatticeTowerOptimization:InvalidJointModel', ...
        'Unsupported joint model: %s.', cfg.Analysis.JointModel);
end

masterNode = nodeMap(masterOriginal);
zLatticeTop = max(nodes(unique(elementNodes(:)), 3));
topTolerance = max(1, abs(zLatticeTop)) * 1e-10;
topNodes = unique(elementNodes(abs(nodes(elementNodes(:, 1), 3) ...
    - zLatticeTop) < topTolerance, 1));
topNodes = unique([topNodes; elementNodes(abs(nodes(elementNodes(:, 2), 3) ...
    - zLatticeTop) < topTolerance, 2)]);
topNodes(topNodes == masterNode) = [];

baseTolerance = max(1, g.Db) * 1e-10;
baseNodes = find(abs(nodes(:, 3)) < baseTolerance);

elements = table((1:nElement).', originalID, elementNodes(:, 1), ...
    elementNodes(:, 2), typeCode, memberClass, panel, groupID, lengths, ...
    'VariableNames', {'ElementID', 'OriginalElementID', 'NodeI', 'NodeJ', ...
    'TypeCode', 'MemberClass', 'Panel', 'GroupID', 'Length_mm'});
groups = table((1:nGroup).', groupPanel, groupClass, groupName, ...
    'VariableNames', {'GroupID', 'Panel', 'MemberClass', 'GroupName'});
groups.TotalMemberLength_mm = accumarray(groupID, lengths, ...
    [nGroup, 1], @sum, 0);
groups.MaximumMemberLength_mm = accumarray(groupID, lengths, ...
    [nGroup, 1], @max, 0);

model.Nodes = nodes;
model.OriginalNodeIDs = activeOriginal;
model.Elements = elements;
model.Groups = groups;
model.Release = release;
model.BaseNodes = baseNodes;
model.TopSlaveNodes = topNodes;
model.MasterNode = masterNode;
model.LatticeTopElevation_mm = zLatticeTop;
model.LoadElevation_mm = nodes(masterNode, 3);
model.TopologyName = cfg.Geometry.TopologyNames{g.Topology};

if isempty(baseNodes) || isempty(topNodes)
    error('LatticeTowerOptimization:BoundaryIdentificationFailure', ...
        'Base supports or transition rigid-body nodes could not be identified.');
end



model.Constraint = lt_constraint_matrix(model);

end

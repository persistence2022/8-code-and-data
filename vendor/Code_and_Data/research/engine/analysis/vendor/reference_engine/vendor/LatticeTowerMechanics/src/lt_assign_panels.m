function panel = lt_assign_panels(nodes, elementNodes, typeCode, Nseg)


legMask = abs(typeCode - 0.3) < 1e-8;
if ~any(legMask)
    error('LatticeTowerOptimization:MissingLegMembers', ...
        'No tower-leg members were generated.');
end

legNodeIDs = unique(elementNodes(legMask, :));
zLeg = nodes(legNodeIDs, 3);
scale = max(max(abs(zLeg)), 1);
zRounded = round(zLeg / (scale * 1e-10)) * (scale * 1e-10);
zLevels = unique(zRounded, 'sorted');

stride = (numel(zLevels) - 1) / Nseg;
if abs(stride - round(stride)) > 1e-8 || stride < 1
    error('LatticeTowerOptimization:PanelIdentificationFailure', ...
        ['Tower-leg elevation levels (%d) are inconsistent with Nseg = %d.'], ...
        numel(zLevels), Nseg);
end
stride = round(stride);
boundaryIndex = 1 + (0:Nseg) * stride;
boundaries = zLevels(boundaryIndex);
centers = 0.5 .* (boundaries(1:end-1) + boundaries(2:end));

zMid = 0.5 .* (nodes(elementNodes(:, 1), 3) ...
    + nodes(elementNodes(:, 2), 3));
panel = zeros(size(zMid));
for i = 1:numel(zMid)
    [~, panel(i)] = min(abs(zMid(i) - centers));
end

topCrossbar = abs(typeCode - 0.22) < 1e-8;
panel(topCrossbar) = Nseg;

end


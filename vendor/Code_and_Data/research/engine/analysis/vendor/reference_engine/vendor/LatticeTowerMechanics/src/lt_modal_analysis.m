function modal = lt_modal_analysis(model, system, sections, sectionID, cfg)





massFormulation = 'lumped';
if isfield(cfg.Frequency,'MassModel')
    massFormulation = char(cfg.Frequency.MassModel);
end
if ~ismember(lower(string(massFormulation)),["lumped","consistent"])
    error('LatticeTowerMechanics:InvalidMassModel','Use lumped or consistent mass.');
end

tubular = lt_read_tubular_geometry(cfg.Frequency.TubularWorkbook, ...
    cfg.Frequency.TubularSheet, cfg.Material.Density);
if abs(tubular.BottomElevation_mm(1) - model.LoadElevation_mm) > 1e-7
    error('LatticeTowerOptimization:TubularInterfaceMismatch', ...
        ['Tubular bottom elevation %.6f mm does not match the transition-', ...
         'top master elevation %.6f mm.'], ...
        tubular.BottomElevation_mm(1), model.LoadElevation_mm);
end

nLatticeNode = size(model.Nodes, 1);
nLatticeDof = 6 * nLatticeNode;
nTube = tubular.SegmentCount;
nAugmentedNode = nLatticeNode + nTube + 1;
nAugmentedDof = 6 * nAugmentedNode;
K = sparse(nAugmentedDof, nAugmentedDof);
K(1:nLatticeDof, 1:nLatticeDof) = system.K;
M = sparse(nAugmentedDof,nAugmentedDof);
latticeMass = 0;
for elementID = 1:height(model.Elements)
    group = model.Elements.GroupID(elementID);
    section = sections(sectionID(group), :);
    memberMass = cfg.Material.Density * section.Area_mm2 ...
        * model.Elements.Length_mm(elementID);
    latticeMass = latticeMass + memberMass;
    ni = model.Elements.NodeI(elementID); nj = model.Elements.NodeJ(elementID);
    element = lt_frame3d_element(model.Nodes(ni,:),model.Nodes(nj,:), ...
        section,cfg.Material,model.Release(elementID,:));
    localMass = lt_frame3d_mass_local(cfg.Material.Density, ...
        section.Area_mm2,section.J_mm4,element.Length,massFormulation);
    if strcmpi(massFormulation,'consistent')
        A = element.ReleaseData.ElasticTransformation;
        localMass = A.'*localMass*A;
    end
    dofs = [6*(ni-1)+(1:6),6*(nj-1)+(1:6)];
    M(dofs,dofs) = M(dofs,dofs) + element.T.'*localMass*element.T;
end

for segment = 1:nTube
    if segment == 1
        nodeI = model.MasterNode;
    else
        nodeI = nLatticeNode + segment - 1;
    end
    nodeJ = nLatticeNode + segment;
    xi = [0, 0, tubular.BottomElevation_mm(segment)];
    xj = [0, 0, tubular.TopElevation_mm(segment)];
    section = meanTubularSection(tubular, segment);
    element = lt_frame3d_element(xi, xj, section, cfg.Material, ...
        false(1, 12));
    dofs = [6 * (nodeI - 1) + (1:6), 6 * (nodeJ - 1) + (1:6)];
    K(dofs, dofs) = K(dofs, dofs) + element.KGlobal;
    localMass = lt_frame3d_mass_local(cfg.Material.Density, ...
        section.Area_mm2,section.J_mm4,element.Length,massFormulation);
    M(dofs,dofs) = M(dofs,dofs) + element.T.'*localMass*element.T;
end
K = 0.5 * (K + K.');

masterDofs = 6 * (model.MasterNode - 1) + (1:6);
M(masterDofs,masterDofs) = M(masterDofs,masterDofs) ...
    + lt_point_mass_matrix(cfg.Frequency.TransitionPieceMass_kg,zeros(3,1),zeros(3));
hubNode = nAugmentedNode;
hubDofs = 6 * (hubNode - 1) + (1:6);
equipmentMass = cfg.Frequency.NacelleMass_kg ...
    + cfg.Frequency.RotorMass_kg ...
    + cfg.Frequency.AdditionalTopMass_kg;
equipmentOffset = zeros(3,1); equipmentInertia = zeros(3);
if isfield(cfg.Frequency,'EquipmentOffsetFromHub_mm')
    equipmentOffset = cfg.Frequency.EquipmentOffsetFromHub_mm;
end
if isfield(cfg.Frequency,'EquipmentInertiaAtCOM_kg_mm2')
    equipmentInertia = cfg.Frequency.EquipmentInertiaAtCOM_kg_mm2;
end
M(hubDofs,hubDofs) = M(hubDofs,hubDofs) ...
    + lt_point_mass_matrix(equipmentMass,equipmentOffset,equipmentInertia);
M = 0.5*(M+M.');

nLatticeReduced = size(system.Constraint.C, 2);
nReduced = nLatticeReduced + 6 * nTube;
C = sparse(nAugmentedDof, nReduced);
C(1:nLatticeDof, 1:nLatticeReduced) = system.Constraint.C;
tubeRows = nLatticeDof + (1:6 * nTube);
tubeColumns = nLatticeReduced + (1:6 * nTube);
C(tubeRows, tubeColumns) = speye(6 * nTube);
offset = [0; 0; tubular.HubElevation_mm ...
    - tubular.TopElevation_mm(end)];
B = [eye(3), -lt_skew(offset); zeros(3), eye(3)];
hubRows = 6 * (hubNode - 1) + (1:6);
topTubeColumns = nLatticeReduced + 6 * (nTube - 1) + (1:6);
C(hubRows, topTubeColumns) = B;

Kr = C.' * K * C;
Mr = C.' * M * C;
audit = lt_solve_flexible_modes(Kr,Mr,cfg.Frequency.NumberOfModes);
frequencies = audit.Frequencies_Hz;
oneP = cfg.Frequency.OneP_Hz;
rawSeparation = abs(frequencies - oneP) / oneP;
lowerFrequency = frequencies * (1 - cfg.Frequency.UncertaintyFraction);
upperFrequency = frequencies * (1 + cfg.Frequency.UncertaintyFraction);
robustDistance = max(0, max(lowerFrequency - oneP, oneP - upperFrequency));
robustSeparation = robustDistance / oneP;

modal.Frequencies_Hz = frequencies;
modal.FirstFrequency_Hz = frequencies(1);
modal.RawSeparationRatio = rawSeparation(1);
modal.RobustSeparationRatio = robustSeparation(1);
modal.ConstraintRatio = cfg.Frequency.RequiredSeparation ...
    / max(robustSeparation(1), realmin);
modal.TubularMass_kg = tubular.TotalMass_kg;
modal.TransitionPieceMass_kg = cfg.Frequency.TransitionPieceMass_kg;
modal.TopEquipmentMass_kg = equipmentMass;
modal.TotalExternalDynamicMass_kg = tubular.TotalMass_kg ...
    + cfg.Frequency.TransitionPieceMass_kg + equipmentMass;
modal.TopEquivalentMass_kg = cfg.Frequency.TransitionPieceMass_kg ...
    + equipmentMass;
modal.TubularSegmentCount = nTube;
modal.HubElevation_mm = tubular.HubElevation_mm;
modal.LatticeMass_kg = latticeMass;
modal.TotalPhysicalMass_kg = latticeMass+modal.TotalExternalDynamicMass_kg;
modal.MassModel = massFormulation;
modal.RelativeEigenResiduals = audit.RelativeEigenResiduals;
modal.MassOrthogonalityError = audit.MassOrthogonalityError;
modal.ReducedModes = audit.ReducedModes;
modal.EquipmentOffsetFromHub_mm = equipmentOffset(:).';
modal.EquipmentInertiaAtCOM_kg_mm2 = equipmentInertia;
modal.ReleaseMassModel = 'static elastic transformation of internal release coordinates';
modal.RigidTranslationMass_kg = zeros(1,3);
for axis = 1:3
    rigid = zeros(nAugmentedDof,1); rigid(axis:6:end) = 1;
    modal.RigidTranslationMass_kg(axis) = rigid.'*M*rigid;
end
if max(abs(modal.RigidTranslationMass_kg-modal.TotalPhysicalMass_kg)) ...
        > 1e-9*max(1,modal.TotalPhysicalMass_kg)
    error('LatticeTowerMechanics:ModalMassLedgerMismatch', ...
        'Rigid-translation inertia disagrees with the physical mass ledger.');
end

end


function section = meanTubularSection(tubular, segment)

d0 = tubular.BottomDiameter_mm(segment);
d1 = tubular.TopDiameter_mm(segment);
t = tubular.Thickness_mm(segment);
meanDiameter = (d0 + d1) / 2;
section.Area_mm2 = pi * t * (meanDiameter - t);
gaussOffset = (d1 - d0) / (2 * sqrt(3));
diameters = meanDiameter + [-gaussOffset, gaussOffset];
inner = diameters - 2 * t;
section.I_mm4 = mean(pi / 64 * (diameters.^4 - inner.^4));
section.J_mm4 = 2 * section.I_mm4;

end


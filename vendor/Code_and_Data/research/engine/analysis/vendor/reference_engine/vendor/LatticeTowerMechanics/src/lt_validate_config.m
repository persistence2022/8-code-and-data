function cfg = lt_validate_config(cfg)


[cfg.Load.GravityAxialScale,cfg.Load.GravityTransverseScale] = lt_gravity_scales(cfg.Load);
if ~isfield(cfg.Analysis,'MemberForceCheck'),cfg.Analysis.MemberForceCheck='end-only-legacy';end
if ~isfield(cfg.Analysis,'LoadBatchSize'),cfg.Analysis.LoadBatchSize=128;end
if ~isfield(cfg.Analysis,'AnglePhaseDeg'),cfg.Analysis.AnglePhaseDeg=0;end
if ~isfield(cfg.Design,'IncludeShearTorsion'),cfg.Design.IncludeShearTorsion=false;end
mustBeMember(cfg.Analysis.MemberForceCheck,{'whole-member-uniform','end-only-legacy'});
mustBeMember(cfg.Analysis.JointModel,{'legacy-partial','pinned-braces','rigid'});
validateattributes(cfg.Analysis.LoadBatchSize,{'numeric'},{'scalar','finite','integer','positive'});
validateattributes(cfg.Analysis.AnglePhaseDeg,{'numeric'},{'scalar','finite'});
validateattributes(cfg.Material.E,{'numeric'},{'scalar','finite','positive'});
validateattributes(cfg.Material.G,{'numeric'},{'scalar','finite','positive'});
validateattributes(cfg.Material.Density,{'numeric'},{'scalar','finite','positive'});
validateattributes(cfg.Material.Gravity,{'numeric'},{'scalar','finite','nonnegative'});
validateattributes(cfg.Design.EffectiveLengthFactorLeg,{'numeric'},{'scalar','finite','positive'});
validateattributes(cfg.Design.EffectiveLengthFactorBrace,{'numeric'},{'scalar','finite','positive'});
cfg.Fatigue=lt_validate_fatigue_options(cfg.Fatigue);
validateattributes(cfg.Load.Matrix,{'numeric'},{'real','finite','size',[16 5]});
validateattributes(cfg.Design.LegSlendernessLimit,{'numeric'},{'real','scalar','finite','positive'});
validateattributes(cfg.Design.BraceSlendernessLimit,{'numeric'},{'real','scalar','finite','positive'});
validateattributes(cfg.Analysis.EquilibriumTolerance,{'numeric'},{'real','scalar','finite','positive'});
validateattributes(cfg.Analysis.LinearSolveTolerance,{'numeric'},{'real','scalar','finite','positive'});
validateattributes(cfg.Analysis.MaximumConditionEstimate,{'numeric'},{'real','scalar','finite','positive'});
validateattributes(cfg.Material.FDesign_MPa,{'numeric'},{'real','vector','finite','positive'});
validateattributes(cfg.Material.Fy_MPa,{'numeric'},{'real','vector','finite','positive'});
mustBeMember(cfg.Design.IncludeShearTorsion,[false true]);

mustBeMember(cfg.Geometry.Topology, 1:6);
mustBeInteger(cfg.Geometry.Edge);
mustBeGreaterThanOrEqual(cfg.Geometry.Edge, 3);
mustBeInteger(cfg.Geometry.Nseg);
mustBePositive(cfg.Geometry.Nseg);
mustBePositive(cfg.Geometry.Db);
mustBeGreaterThan(cfg.Geometry.Eta, 0);
mustBeLessThanOrEqual(cfg.Geometry.Eta, 1);

if cfg.Geometry.Topology == 6 && mod(cfg.Geometry.Edge, 2) ~= 0
    error('LatticeTowerOptimization:InvalidVShape', ...
        'V-shape topology requires an even number of edges.');
end

if ~isequal(size(cfg.Load.Matrix), [16, 5])
    error('LatticeTowerOptimization:InvalidLoadMatrix', ...
        'Load.Matrix must contain 16 rows and 5 columns.');
end
if any(~isfinite(cfg.Load.Matrix), 'all')
    error('LatticeTowerOptimization:InvalidLoadMatrix', ...
        'Load.Matrix contains non-finite values.');
end
if any(cfg.Load.Matrix(:, 5) <= 0)
    error('LatticeTowerOptimization:InvalidGravityFactor', ...
        'All self-weight factors must be positive.');
end
if ~cfg.Load.UpperGravityIncludedInFz
    error('LatticeTowerOptimization:UnsupportedGravityDefinition', ...
        ['The load convention requires Fz to include gravity above the transition ', ...
         'segment.']);
end

if numel(cfg.Material.ThicknessUpper_mm) ~= numel(cfg.Material.FDesign_MPa) || ...
        numel(cfg.Material.FDesign_MPa) ~= numel(cfg.Material.Fy_MPa)
    error('LatticeTowerOptimization:InvalidMaterialTable', ...
        'Thickness and strength arrays must have equal lengths.');
end
if any(diff(cfg.Material.ThicknessUpper_mm) <= 0)
    error('LatticeTowerOptimization:InvalidMaterialTable', ...
        'Thickness upper bounds must be strictly increasing.');
end

mustBeGreaterThan(cfg.Design.UtilizationTarget, 0);
mustBeLessThanOrEqual(cfg.Design.UtilizationTarget, 1);
mustBePositive(cfg.Design.LegSlendernessLimit);
mustBePositive(cfg.Design.BraceSlendernessLimit);
if ~(isequal(cfg.Design.TopDisplacementLimit,inf) || ...
        (isfinite(cfg.Design.TopDisplacementLimit) && ...
        cfg.Design.TopDisplacementLimit > 0))
    error('LatticeTowerOptimization:InvalidDisplacementLimit', ...
        'TopDisplacementLimit must be positive or Inf.');
end

if cfg.Fatigue.Enabled
    mustBePositive(cfg.Fatigue.ReferenceMoment_Nmm);
    mustBePositive(cfg.Fatigue.UltimateStrength_MPa);
    mustBePositive(cfg.Fatigue.GammaM);
    mustBePositive(cfg.Fatigue.GammaN);
    mustBePositive(cfg.Fatigue.GammaF);
    mustBePositive(cfg.Fatigue.ReferenceThickness_mm);
    mustBePositive(cfg.Fatigue.AllowableDamage);
    if ~isfile(cfg.Fatigue.MarkovWorkbook)
        error('LatticeTowerOptimization:MissingMarkovWorkbook', ...
            'Markov workbook not found: %s', cfg.Fatigue.MarkovWorkbook);
    end
end

if ~isscalar(cfg.Fatigue.TransferBatchSize) ...
        || cfg.Fatigue.TransferBatchSize < 1 ...
        || cfg.Fatigue.TransferBatchSize ~= ...
        floor(cfg.Fatigue.TransferBatchSize)
    error('LatticeTowerOptimization:InvalidFatigueTransferBatchSize', ...
        'Fatigue.TransferBatchSize must be a positive integer.');
end
if cfg.Frequency.Enabled
    mustBePositive(cfg.Frequency.OneP_Hz);
    mustBeGreaterThan(cfg.Frequency.RequiredSeparation, 0);
    mustBeLessThan(cfg.Frequency.RequiredSeparation, 1);
    mustBeGreaterThanOrEqual(cfg.Frequency.UncertaintyFraction, 0);
    mustBeLessThan(cfg.Frequency.UncertaintyFraction, 1);
    mustBeInteger(cfg.Frequency.NumberOfModes);
    mustBePositive(cfg.Frequency.NumberOfModes);
    if ~isfile(cfg.Frequency.TubularWorkbook)
        error('LatticeTowerOptimization:MissingTubularWorkbook', ...
            'Tubular geometry workbook not found: %s', ...
            cfg.Frequency.TubularWorkbook);
    end
    massFields = [cfg.Frequency.NacelleMass_kg, ...
        cfg.Frequency.RotorMass_kg, ...
        cfg.Frequency.TransitionPieceMass_kg, ...
        cfg.Frequency.AdditionalTopMass_kg];
    if any(~isfinite(massFields)) || any(massFields < 0) || ...
            sum(massFields) <= 0
        error('LatticeTowerOptimization:InvalidTopMass', ...
            'Frequency masses must be finite, nonnegative, and sum positive.');
    end
end

validStabilityEquations = {'legacy-paper', 'conservative-resultant'};
if ~any(strcmpi(cfg.Design.StabilityEquation, validStabilityEquations))
    error('LatticeTowerOptimization:InvalidStabilityEquation', ...
        'Unsupported Design.StabilityEquation: %s.', ...
        cfg.Design.StabilityEquation);
end
if ~any(strcmpi(cfg.Design.RoundTubeSectionClass, {'A', 'B', 'C', 'D'}))
    error('LatticeTowerOptimization:InvalidRoundTubeSectionClass', ...
        'Design.RoundTubeSectionClass must be A, B, C, or D.');
end

mustBePositive(cfg.Section.Dmin);
mustBeGreaterThan(cfg.Section.Dmax, cfg.Section.Dmin);
mustBePositive(cfg.Section.Dstep);
mustBePositive(cfg.Section.MinDoverT);
mustBeGreaterThan(cfg.Section.MaxDoverT, cfg.Section.MinDoverT);
mustBePositive(cfg.Section.MinimumThickness);
if ~strcmpi(cfg.Section.Shape, 'CHS')
    error('LatticeTowerOptimization:UnsupportedSectionShape', ...
        ['All physical members in this program must use circular hollow ', ...
         'sections (CHS).']);
end
if ~strcmpi(cfg.Section.LibraryMode, 'custom-parametric-extension')
    error('LatticeTowerOptimization:InvalidSectionLibraryMode', ...
        'Unsupported Section.LibraryMode: %s.', cfg.Section.LibraryMode);
end

mustBeInteger(cfg.Optimization.MaxGrowIterations);
mustBePositive(cfg.Optimization.MaxGrowIterations);
mustBeGreaterThanOrEqual(cfg.Optimization.GrowTolerance, 0);
mustBeInteger(cfg.Optimization.MaxPolishSweeps);
mustBePositive(cfg.Optimization.MaxPolishSweeps);
mustBeGreaterThan(cfg.Optimization.MinimumUpgradeFactor, 1);
mustBeGreaterThan(cfg.Optimization.InfiniteUtilizationUpgradeFactor, 1);
validPolishModes = {'hybrid', 'adaptive', 'exhaustive', 'adjacent'};
if ~any(strcmpi(cfg.Optimization.PolishSearchMode, validPolishModes))
    error('LatticeTowerOptimization:InvalidPolishMode', ...
        ['Optimization.PolishSearchMode must be hybrid, adaptive, ', ...
         'exhaustive, or adjacent.']);
end
mustBeInteger(cfg.Optimization.MaxAdaptiveSweeps);
mustBePositive(cfg.Optimization.MaxAdaptiveSweeps);
mustBeInteger(cfg.Optimization.AdaptiveAuditWindow);
mustBeGreaterThanOrEqual(cfg.Optimization.AdaptiveAuditWindow, 0);
mustBeInteger(cfg.Optimization.AdaptiveSentinelCount);
mustBeGreaterThanOrEqual(cfg.Optimization.AdaptiveSentinelCount, 0);
if cfg.Optimization.RequireFullLocalCertificate && ...
        strcmpi(cfg.Optimization.PolishSearchMode, 'adaptive')
    error('LatticeTowerOptimization:IncompatibleCertificationMode', ...
        ['Adaptive mode cannot issue an exhaustive local certificate. ', ...
         'Use hybrid or exhaustive, or set ', ...
         'RequireFullLocalCertificate=false.']);
end
if ~(isinf(cfg.Optimization.MaxEnvelopeEvaluations) || ...
        (isfinite(cfg.Optimization.MaxEnvelopeEvaluations) && ...
        cfg.Optimization.MaxEnvelopeEvaluations >= 1 && ...
        mod(cfg.Optimization.MaxEnvelopeEvaluations, 1) == 0))
    error('LatticeTowerOptimization:InvalidEvaluationLimit', ...
        'MaxEnvelopeEvaluations must be a positive integer or Inf.');
end

cfg.Geometry.Hwt = cfg.Geometry.TotalHeight ...
    - cfg.Geometry.BladeDiameter / 2 - cfg.Geometry.BladeTipGap;
cfg.Geometry.Hlattice = cfg.Geometry.Hwt ...
    - cfg.Geometry.TransitionHeight;
cfg.Geometry.Dt = cfg.Geometry.Eta * cfg.Geometry.Db;

if cfg.Geometry.Hlattice <= 0
    error('LatticeTowerOptimization:InvalidHeight', ...
        'The derived lattice height must be positive.');
end

validAngleModes = {'two', 'grid', 'custom'};
if ~any(strcmpi(cfg.Analysis.AngleMode, validAngleModes))
    error('LatticeTowerOptimization:InvalidAngleMode', ...
        'AngleMode must be two, grid, or custom.');
end
if strcmpi(cfg.Analysis.AngleMode, 'grid')
    mustBeGreaterThan(cfg.Analysis.AngleStepDeg, 0);
end
if strcmpi(cfg.Analysis.AngleMode, 'custom') && ...
        isempty(cfg.Analysis.CustomAnglesDeg)
    error('LatticeTowerOptimization:MissingCustomAngles', ...
        'CustomAnglesDeg cannot be empty in custom angle mode.');
end
mustBePositive(cfg.Analysis.EquilibriumTolerance);
if cfg.Analysis.ZeroStiffnessTolerance ~= 0
    error('LatticeTowerOptimization:InvalidZeroStiffnessTolerance', ...
        ['Analysis.ZeroStiffnessTolerance must remain zero. Relative ', ...
         'cutoffs are invalid for mixed translation/rotation stiffness.']);
end
mustBePositive(cfg.Analysis.LinearSolveTolerance);
mustBeInteger(cfg.Analysis.MaximumIterativeRefinements);
mustBeGreaterThanOrEqual(cfg.Analysis.MaximumIterativeRefinements, 0);

if ~isempty(cfg.Optimization.InitialSectionIDs)
    if any(~isfinite(cfg.Optimization.InitialSectionIDs)) || ...
            any(cfg.Optimization.InitialSectionIDs < 1) || ...
            any(mod(cfg.Optimization.InitialSectionIDs, 1) ~= 0)
        error('LatticeTowerOptimization:InvalidInitialSections', ...
            'InitialSectionIDs must contain positive integer section IDs.');
    end
    cfg.Optimization.InitialSectionIDs = ...
        cfg.Optimization.InitialSectionIDs(:);
end

if isfield(cfg, 'MultiResolution') && cfg.MultiResolution.Enabled
    if ~any(strcmpi(cfg.MultiResolution.Profile, ...
            {'publication', 'screening'}))
        error('LatticeTowerOptimization:InvalidRunProfile', ...
            'MultiResolution.Profile must be publication or screening.');
    end
    mustBeGreaterThan(cfg.MultiResolution.CoarseAngleStepDeg, 0);
    mustBeGreaterThan(cfg.MultiResolution.FinalAngleStepDeg, 0);
    if cfg.MultiResolution.FinalAngleStepDeg > ...
            cfg.MultiResolution.CoarseAngleStepDeg
        error('LatticeTowerOptimization:InvalidDirectionRefinement', ...
            ['MultiResolution.FinalAngleStepDeg must not exceed ', ...
             'CoarseAngleStepDeg.']);
    end
    if ~any(strcmpi(cfg.MultiResolution.CoarsePolishSearchMode, ...
            validPolishModes))
        error('LatticeTowerOptimization:InvalidCoarsePolishMode', ...
            'Unsupported coarse multi-resolution polish mode.');
    end
    if ~any(strcmpi(cfg.MultiResolution.FinalPolishSearchMode, ...
            validPolishModes))
        error('LatticeTowerOptimization:InvalidFinalPolishMode', ...
            'Unsupported final multi-resolution polish mode.');
    end
    if cfg.MultiResolution.RequireFinalLocalCertificate && ...
            any(strcmpi(cfg.MultiResolution.FinalPolishSearchMode, ...
            {'adaptive', 'adjacent'}))
        error('LatticeTowerOptimization:InvalidFinalCertificateMode', ...
            ['A final local certificate requires hybrid or exhaustive ', ...
             'polishing.']);
    end
end

end

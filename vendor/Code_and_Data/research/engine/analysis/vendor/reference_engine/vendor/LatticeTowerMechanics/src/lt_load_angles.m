function anglesRad = lt_load_angles(cfg)





edge = cfg.Geometry.Edge;
switch lower(cfg.Analysis.AngleMode)
    case 'two'
        anglesRad = [0, pi / edge];
    case 'grid'
        phaseDeg = 0;
        if isfield(cfg.Analysis, 'AnglePhaseDeg')
            phaseDeg = cfg.Analysis.AnglePhaseDeg;
        end
        anglesDeg = lt_direction_grid(cfg.Analysis.AngleStepDeg, phaseDeg);
        anglesRad = deg2rad(anglesDeg);
    case 'custom'
        requested = cfg.Analysis.CustomAnglesDeg;
        if ~isnumeric(requested) || ~isreal(requested) || isempty(requested) ...
                || any(~isfinite(requested), 'all')
            error('LatticeTowerOptimization:InvalidCustomDirections', ...
                'CustomAnglesDeg must be a nonempty finite real numeric array.');
        end
        anglesDeg = mod(requested(:).', 360);
        anglesRad = deg2rad(unique(anglesDeg, 'sorted'));
    otherwise
        error('LatticeTowerOptimization:InvalidAngleMode', ...
            'Unsupported angle mode: %s.', cfg.Analysis.AngleMode);
end

anglesRad = unique(anglesRad, 'stable');

end

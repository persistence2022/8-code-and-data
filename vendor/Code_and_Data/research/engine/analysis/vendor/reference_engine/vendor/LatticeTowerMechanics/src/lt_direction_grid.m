function anglesDeg = lt_direction_grid(stepDeg, phaseDeg, periodDeg)





if nargin < 2 || isempty(phaseDeg), phaseDeg = 0; end
if nargin < 3 || isempty(periodDeg), periodDeg = 360; end
if ~isnumeric(periodDeg) || ~isreal(periodDeg) || ~isscalar(periodDeg) ...
        || ~isfinite(periodDeg) || periodDeg <= 0 || periodDeg > 360
    error('LatticeTowerOptimization:InvalidDirectionPeriod', ...
        'The explicit diagnostic period must lie in (0,360].');
end
if ~isnumeric(stepDeg) || ~isreal(stepDeg) || ~isscalar(stepDeg) ...
        || ~isfinite(stepDeg) || stepDeg <= 0 || stepDeg > periodDeg
    error('LatticeTowerOptimization:InvalidDirectionStep', ...
        'The direction step must lie in (0,period].');
end
if ~isnumeric(phaseDeg) || ~isreal(phaseDeg) || ~isscalar(phaseDeg) ...
        || ~isfinite(phaseDeg)
    error('LatticeTowerOptimization:InvalidDirectionPhase', ...
        'Direction phase must be a finite real scalar.');
end
n = ceil(periodDeg / stepDeg);
anglesDeg = mod((0:n-1) * stepDeg + mod(phaseDeg, periodDeg), periodDeg);
anglesDeg = unique(anglesDeg, 'sorted');
end

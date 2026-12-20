function newID = lt_select_upgrade(currentID, utilization, mode, ...
    sections, cfg)


target = cfg.Design.UtilizationTarget;
if any(strcmpi(char(mode), {'D-over-t', 'D-over-t-code'}))
    factor = max(utilization, cfg.Optimization.MinimumUpgradeFactor);
elseif any(strcmpi(char(mode), {'fatigue', ...
        'top-displacement-linear-screen', 'frequency-robust'}))
    factor = max(utilization, cfg.Optimization.MinimumUpgradeFactor);
else
    factor = max(utilization / target, ...
        cfg.Optimization.MinimumUpgradeFactor);
end
if ~isfinite(factor)
    factor = cfg.Optimization.InfiniteUtilizationUpgradeFactor;
end
current = sections(currentID, :);

requiredA = current.Area_mm2;
requiredW = current.W_mm3;
requiredI = current.I_mm4;
requiredR = current.RadiusGyration_mm;
maximumDoverT = cfg.Section.MaxDoverT;

switch lower(char(mode))
    case 'strength'
        requiredA = requiredA * factor;
        requiredW = requiredW * factor;
    case 'stability'
        requiredA = requiredA * sqrt(factor);
        requiredW = requiredW * sqrt(factor);
        requiredI = requiredI * sqrt(factor);
        requiredR = requiredR * factor^0.25;
    case 'slenderness'
        requiredR = requiredR * factor;
    case {'d-over-t', 'd-over-t-code', 'local-buckling'}
        maximumDoverT = current.DoverT / factor;
    otherwise
        requiredA = requiredA * sqrt(factor);
        requiredW = requiredW * sqrt(factor);
        requiredI = requiredI * factor^0.25;
end

largerMass = sections.Area_mm2 > current.Area_mm2 * (1 + 1e-10);
capacityMask = sections.Area_mm2 >= requiredA ...
    & sections.W_mm3 >= requiredW ...
    & sections.I_mm4 >= requiredI ...
    & sections.RadiusGyration_mm >= requiredR ...
    & sections.DoverT <= maximumDoverT * (1 + 1e-10);
candidates = find(largerMass & capacityMask);

if ~isempty(candidates)
    newID = candidates(1);
    return;
end


candidates = find(largerMass);
if isempty(candidates)
    newID = currentID;
    return;
end
score = min([ ...
    sections.Area_mm2(candidates) / max(requiredA, eps), ...
    sections.W_mm3(candidates) / max(requiredW, eps), ...
    sections.I_mm4(candidates) / max(requiredI, eps), ...
    sections.RadiusGyration_mm(candidates) / max(requiredR, eps)], [], 2);
[~, index] = max(score);
newID = candidates(index);

end

function stress = lt_stress_fixed_fibre(force, section, phiRad)




validateattributes(force, {'numeric'}, {'real', 'finite', '2d'});
validateattributes(phiRad, {'numeric'}, {'real', 'finite', 'vector', 'nonempty'});
if size(force, 1) ~= 6
    error('LatticeTowerOptimization:InvalidSectionForceShape', 'Force needs six rows.');
end
if any(~isfinite([section.Area_mm2 section.I_mm4 section.D_mm])) ...
        || any([section.Area_mm2 section.I_mm4 section.D_mm] <= 0)
    error('LatticeTowerOptimization:InvalidStressSection', 'Section A, I, D must be positive.');
end
y = (section.D_mm / 2) * cos(phiRad(:)); z = (section.D_mm / 2) * sin(phiRad(:));
stress = ones(numel(phiRad), 1) * force(1, :) / section.Area_mm2 ...
    + z * force(5, :) / section.I_mm4 - y * force(6, :) / section.I_mm4;
end


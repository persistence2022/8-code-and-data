function sections = lt_section_library(cfg)


Dvalues = cfg.Section.Dmin:cfg.Section.Dstep:cfg.Section.Dmax;
D = zeros(0, 1);
T = zeros(0, 1);

for diameter = Dvalues
    if diameter <= cfg.Section.SmallDiameterLimit
        nChoices = cfg.Section.SmallDiameterChoices;
    else
        nChoices = cfg.Section.LargeDiameterChoices;
    end
    thicknesses = round(linspace( ...
        diameter / cfg.Section.MaxDoverT, ...
        diameter / cfg.Section.MinDoverT, nChoices));
    thicknesses = unique(max(thicknesses, cfg.Section.MinimumThickness));
    for thickness = thicknesses
        diameterToThickness = diameter / thickness;
        if thickness < diameter / 2 && ...
                diameterToThickness >= cfg.Section.MinDoverT - 1e-12 && ...
                diameterToThickness <= cfg.Section.MaxDoverT + 1e-12
            D(end + 1, 1) = diameter;
            T(end + 1, 1) = thickness;
        end
    end
end

[uniquePairs, ~] = unique([D, T], 'rows', 'stable');
D = uniquePairs(:, 1);
T = uniquePairs(:, 2);
d = D - 2 .* T;
A = pi / 4 .* (D.^2 - d.^2);
I = pi / 64 .* (D.^4 - d.^4);
J = 2 .* I;
W = I ./ (D / 2);
RadiusGyration = sqrt(I ./ A);
DoverT = D ./ T;
[FDesign, Fy] = lt_material_strength(T, cfg.Material);
MassPerLength = cfg.Material.Density .* A;
SectionType = repmat(string(cfg.Section.Shape), numel(D), 1);
LibraryMode = repmat(string(cfg.Section.LibraryMode), numel(D), 1);

sections = table((1:numel(D)).', D, T, A, I, J, W, ...
    RadiusGyration, DoverT, FDesign, Fy, MassPerLength, ...
    SectionType, LibraryMode, ...
    'VariableNames', {'ID', 'D_mm', 'T_mm', 'Area_mm2', 'I_mm4', ...
    'J_mm4', 'W_mm3', 'RadiusGyration_mm', 'DoverT', ...
    'FDesign_MPa', 'Fy_MPa', 'MassPerLength_kg_per_mm', ...
    'SectionType', 'LibraryMode'});



sections = sortrows(sections, {'Area_mm2', 'I_mm4', 'D_mm', 'T_mm'}, ...
    {'ascend', 'ascend', 'ascend', 'ascend'});
sections.ID = (1:height(sections)).';

if any(sections.DoverT < cfg.Section.MinDoverT - 1e-12) || ...
        any(sections.DoverT > cfg.Section.MaxDoverT + 1e-12)
    error('LatticeTowerOptimization:InvalidSectionRatio', ...
        'The generated section library violates its D/t bounds.');
end
if any(sections.SectionType ~= "CHS")
    error('LatticeTowerOptimization:UnsupportedSectionShape', ...
        'The generated library contains a non-CHS section.');
end

end

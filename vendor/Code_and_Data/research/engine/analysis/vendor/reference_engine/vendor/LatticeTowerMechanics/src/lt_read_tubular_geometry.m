function tubular = lt_read_tubular_geometry(workbook, sheet, density)


persistent cachePath cacheSheet cacheDensity cacheValue
pathKey = char(string(workbook));
sheetKey = char(string(sheet));
if ~isempty(cacheValue) && strcmp(cachePath, pathKey) ...
        && strcmp(cacheSheet, sheetKey) && cacheDensity == density
    tubular = cacheValue;
    return;
end
if ~isfile(workbook)
    error('LatticeTowerOptimization:MissingTubularWorkbook', ...
        'Tubular geometry workbook not found: %s', workbook);
end
raw = readmatrix(workbook, 'Sheet', sheet, 'Range', 'C4:H41');
if ~isequal(size(raw), [38, 6]) || any(~isfinite(raw), 'all')
    error('LatticeTowerOptimization:InvalidTubularGeometry', ...
        'Tubular geometry must be a finite 38-by-6 block in C4:H41.');
end
tubular.BottomElevation_mm = raw(:, 1);
tubular.TopElevation_mm = raw(:, 2);
tubular.BottomDiameter_mm = raw(:, 3);
tubular.TopDiameter_mm = raw(:, 4);
tubular.Thickness_mm = raw(:, 5);
tubular.Length_mm = raw(:, 6);
tolerance = 1e-7;
if any(abs(tubular.TopElevation_mm - tubular.BottomElevation_mm ...
        - tubular.Length_mm) > tolerance) ...
        || any(abs(tubular.BottomElevation_mm(2:end) ...
        - tubular.TopElevation_mm(1:end-1)) > tolerance) ...
        || any(abs(tubular.BottomDiameter_mm(2:end) ...
        - tubular.TopDiameter_mm(1:end-1)) > tolerance) ...
        || any(tubular.Thickness_mm <= 0) ...
        || any(2 * tubular.Thickness_mm >= min( ...
        tubular.BottomDiameter_mm, tubular.TopDiameter_mm))
    error('LatticeTowerOptimization:InvalidTubularGeometry', ...
        'Tubular elevations, diameters, lengths, or thicknesses are inconsistent.');
end
hubRows = readcell(workbook, 'Sheet', sheet, 'Range', 'B4:D50');
hubIndex = [];
for row = 1:size(hubRows, 1)
    label = hubRows{row, 1};
    if (ischar(label) || isstring(label)) ...
            && strcmpi(strtrim(string(label)), "Hub Center")
        hubIndex = row;
        break;
    end
end
if isempty(hubIndex)
    error('LatticeTowerOptimization:InvalidHubElevation', ...
        'A Hub Center label was not found in B4:B50.');
end
hubRaw = hubRows{hubIndex, 3};
if isnumeric(hubRaw) && isscalar(hubRaw)
    hubValue = double(hubRaw);
else
    hubValue = str2double(string(hubRaw));
end
if ~isscalar(hubValue) || ~isfinite(hubValue) ...
        || hubValue <= tubular.TopElevation_mm(end)
    error('LatticeTowerOptimization:InvalidHubElevation', ...
        ['The Hub Center row must contain a numeric elevation above the ', ...
         'tubular top in its third cell.']);
end
tubular.HubElevation_mm = hubValue;
areaBottom = pi .* tubular.Thickness_mm .* ...
    (tubular.BottomDiameter_mm - tubular.Thickness_mm);
areaTop = pi .* tubular.Thickness_mm .* ...
    (tubular.TopDiameter_mm - tubular.Thickness_mm);
tubular.SegmentMass_kg = density .* tubular.Length_mm ...
    .* (areaBottom + areaTop) ./ 2;
tubular.TotalMass_kg = sum(tubular.SegmentMass_kg);
tubular.SegmentCount = numel(tubular.Length_mm);

cachePath = pathKey;
cacheSheet = sheetKey;
cacheDensity = density;
cacheValue = tubular;

end

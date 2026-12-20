function markov = lt_read_markov(workbook, sheet, cachePolicy)




if nargin < 3, cachePolicy = 'hash'; end
cachePolicy = validatestring(cachePolicy, {'hash', 'metadata'});
if ~isfile(workbook)
    error('LatticeTowerOptimization:MissingMarkovWorkbook', ...
        'Markov workbook not found: %s', workbook);
end
persistent entries
if isempty(entries)
    entries = struct('Path', {}, 'Sheet', {}, 'Bytes', {}, ...
        'Modified', {}, 'Hash', {}, 'Data', {});
end
path = char(java.io.File(char(workbook)).getCanonicalPath());
sheetKey = char(string(sheet)); info = dir(path);
hit = find(strcmp({entries.Path}, path) & strcmp({entries.Sheet}, sheetKey), 1);
sameMetadata = ~isempty(hit) && entries(hit).Bytes == info.bytes ...
    && entries(hit).Modified == info.datenum;
if sameMetadata && strcmp(cachePolicy, 'metadata')
    markov = entries(hit).Data;
    markov.CachePolicy = cachePolicy; markov.CacheContentVerifiedThisRead = false;
    return;
end
fingerprint = fileHash(path);
if ~isempty(hit) && strcmp(entries(hit).Hash, fingerprint)
    markov = entries(hit).Data;
    markov.CachePolicy = cachePolicy; markov.CacheContentVerifiedThisRead = true;
    entries(hit).Bytes = info.bytes; entries(hit).Modified = info.datenum;
    return;
end
label = readcell(path, 'Sheet', sheet, 'Range', 'A1');
if isempty(label) || (~ischar(label{1}) && ~isstring(label{1}))
    error('LatticeTowerOptimization:UnverifiedMarkovRangeAxis', ...
        'Sheet %s cell A1 must identify the cycle range.', sheetKey);
end
label = char(string(label{1}));
if isempty(regexpi(label, 'cycle\s*range', 'once'))
    error('LatticeTowerOptimization:UnverifiedMarkovRangeAxis', ...
        'Sheet %s A1 must identify Cycle range; no conversion is inferred.', sheetKey);
end
raw = readmatrix(path, 'Sheet', sheet, 'Range', 'A2:DY130');
if ~isequal(size(raw), [129 129])
    error('LatticeTowerOptimization:InvalidMarkovMatrix', ...
        'Sheet %s must contain a 129-by-129 block in A2:DY130.', sheetKey);
end
markov.Mean_kNm = raw(2:end, 1);
markov.CycleRange_kNm = raw(1, 2:end).';
markov.Cycles = raw(2:end, 2:end);
if any(~isfinite(markov.Mean_kNm)) || any(~isfinite(markov.CycleRange_kNm)) ...
        || any(~isfinite(markov.Cycles), 'all') ...
        || any(markov.CycleRange_kNm < 0) || any(markov.Cycles < 0, 'all')
    error('LatticeTowerOptimization:InvalidMarkovMatrix', ...
        'Sheet %s contains invalid axes or counts.', sheetKey);
end
if ~strcmp(fileHash(path), fingerprint)
    error('LatticeTowerOptimization:MarkovChangedDuringRead', ...
        'Workbook changed during import; retry a stable file.');
end
markov.Amplitude_kNm = markov.CycleRange_kNm;
markov.AxisMeaning = 'cycle_range';
markov.DeprecatedFields = {'Amplitude_kNm'};
markov.SourceAxisLabel = label; markov.SourcePath = path;
markov.SourceSheet = sheetKey; markov.SourceSHA256 = fingerprint;
markov.CachePolicy = cachePolicy; markov.CacheContentVerifiedThisRead = true;
entry = struct('Path', path, 'Sheet', sheetKey, 'Bytes', info.bytes, ...
    'Modified', info.datenum, 'Hash', fingerprint, 'Data', markov);
if isempty(hit), entries(end + 1) = entry; else, entries(hit) = entry; end
end

function hash = fileHash(path)
fid = fopen(path, 'rb');
if fid < 0
    error('LatticeTowerOptimization:MarkovReadFailed', 'Cannot open %s.', path);
end
cleaner = onCleanup(@() fclose(fid));
digest = java.security.MessageDigest.getInstance('SHA-256');
while ~feof(fid)
    bytes = fread(fid, 1048576, '*uint8');
    digest.update(typecast(bytes, 'int8'));
end
hash = lower(reshape(dec2hex(typecast(digest.digest(), 'uint8'), 2).', 1, []));
end

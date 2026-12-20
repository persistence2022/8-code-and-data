function [kCondensed, fCondensed, releaseData] = ...
    lt_condense_releases(kLocal, fLocal, releaseMask)


if ~isequal(size(kLocal), [12,12]) || numel(fLocal) ~= 12 ...
        || numel(releaseMask) ~= 12 || any(~isfinite(kLocal), 'all') ...
        || any(~isfinite(fLocal)) || any(~ismember(releaseMask,[0,1]))
    error('LatticeTowerMechanics:InvalidReleaseInput', ...
        'Release condensation requires finite 12-DOF stiffness and loads.');
end
fLocal = fLocal(:);

released = find(releaseMask(:).');
retained = setdiff(1:12, released, 'stable');

releaseData.Released = released;
releaseData.Retained = retained;
releaseData.Khh = zeros(0, 0);
releaseData.Khr = zeros(0, numel(retained));
releaseData.Fh = zeros(0, 1);
releaseData.InverseKhh = zeros(0,0);
releaseData.ElasticTransformation = eye(12);
releaseData.CompatibilityResidual = 0;

if isempty(released)
    kCondensed = kLocal;
    fCondensed = fLocal;
    return;
end

Krr = kLocal(retained, retained);
Krh = kLocal(retained, released);
Khr = kLocal(released, retained);
Khh = kLocal(released, released);
fr = fLocal(retained);
fh = fLocal(released);



scale = ones(size(Khh,1),1);
positive = abs(diag(Khh)) > 0;
scale(positive) = 1 ./ sqrt(abs(diag(Khh(positive,positive))));
D = diag(scale);
scaled = D * Khh * D;
inverseKhh = D * pinv(scaled, 1e-12) * D;
compatibility = max(norm(Khh*inverseKhh*Khr-Khr,'fro') / max(1,norm(Khr,'fro')), ...
    norm(Khh*inverseKhh*fh-fh) / max(1,norm(fh)));
if compatibility > 1e-9
    error('LatticeTowerMechanics:IncompatibleReleasedLoad', ...
        'A released zero-energy mode is loaded or coupled incompatibly.');
end

kReduced = Krr - Krh * inverseKhh * Khr;
fReduced = fr - Krh * inverseKhh * fh;

kCondensed = zeros(12, 12);
fCondensed = zeros(12, 1);
kCondensed(retained, retained) = kReduced;
fCondensed(retained) = fReduced;
kCondensed = 0.5 * (kCondensed + kCondensed.');

releaseData.Khh = Khh;
releaseData.Khr = Khr;
releaseData.Fh = fh;
releaseData.InverseKhh = inverseKhh;
releaseData.ElasticTransformation = zeros(12);
releaseData.ElasticTransformation(retained,retained) = eye(numel(retained));
releaseData.ElasticTransformation(released,retained) = -inverseKhh*Khr;
releaseData.CompatibilityResidual = compatibility;

end

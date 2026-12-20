function pLocal = lt_recover_element_force_batch(element, uGlobal, gammaG)


if size(uGlobal, 1) ~= 12
    error('LatticeTowerOptimization:InvalidElementDisplacementShape', ...
        'Element displacement input must contain 12 rows.');
end
nLoad = size(uGlobal, 2);
gammaG = reshape(gammaG, 1, []);
if isscalar(gammaG)
    gammaG = repmat(gammaG, 1, nLoad);
elseif numel(gammaG) ~= nLoad
    error('LatticeTowerOptimization:InvalidGravityFactorShape', ...
        'One gravity factor is required per displacement column.');
end

qLocal = element.T * uGlobal;
released = element.ReleaseData.Released;
retained = element.ReleaseData.Retained;
fLocal = element.FGravityLocal * gammaG;

if ~isempty(released)
    Khh = element.ReleaseData.Khh;
    Khr = element.ReleaseData.Khr;
    rhs = element.ReleaseData.Fh * gammaG ...
        - Khr * qLocal(retained, :);
    if isfield(element.ReleaseData, 'InverseKhh')
        qLocal(released, :) = element.ReleaseData.InverseKhh * rhs;
    elseif rcond(Khh) < 1e-12
        qLocal(released, :) = pinv(Khh, 1e-12) * rhs;
    else
        qLocal(released, :) = Khh \ rhs;
    end
    residual = Khh*qLocal(released,:) - rhs;
    if norm(residual,'fro') > 1e-8 * max(1,norm(rhs,'fro'))
        error('LatticeTowerMechanics:ReleasedForceRecoveryFailure', ...
            'Released-force equilibrium failed before force zeroing.');
    end
end

pLocal = element.KLocal * qLocal - fLocal;
pLocal(released, :) = 0;

end

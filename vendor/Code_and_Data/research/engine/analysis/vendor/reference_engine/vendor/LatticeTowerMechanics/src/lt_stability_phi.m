function phi = lt_stability_phi(lambda, fy, E, columnCurve)


if ~isscalar(lambda) || ~isscalar(fy) || ~isscalar(E) ...
        || any(~isfinite([lambda, fy, E])) || lambda < 0 || fy <= 0 || E <= 0
    error('LatticeTowerMechanics:InvalidStabilityInput', ...
        'lambda must be finite and nonnegative; fy and E positive scalars.');
end
lambdaBar = lambda / pi * sqrt(fy / E);
switch lower(columnCurve)
    case 'a'
        alpha1 = 0.41;
        alpha2 = 0.986;
        alpha3 = 0.152;
    case 'b'
        alpha1 = 0.65;
        alpha2 = 0.965;
        alpha3 = 0.300;
    otherwise
        error('LatticeTowerOptimization:InvalidColumnCurve', ...
            'ColumnCurve must be a or b.');
end

if lambdaBar <= 0.215
    phi = 1 - alpha1 * lambdaBar^2;
else
    expression = alpha2 + alpha3 * lambdaBar + lambdaBar^2;
    discriminant = max(expression^2 - 4 * lambdaBar^2, 0);

    phi = 2 / (expression + sqrt(discriminant));
end
phi = min(max(phi, realmin), 1);

end

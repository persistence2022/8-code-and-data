function R = lt_rotation_matrix(xi, xj)


axisX = xj(:) - xi(:);
L = norm(axisX);
if L <= eps
    error('LatticeTowerOptimization:ZeroLengthElement', ...
        'Cannot construct local axes for a zero-length element.');
end
axisX = axisX / L;

reference = [0; 0; 1];
if abs(dot(axisX, reference)) > 0.95
    reference = [1; 0; 0];
end
axisY = cross(reference, axisX);
axisY = axisY / norm(axisY);
axisZ = cross(axisX, axisY);
axisZ = axisZ / norm(axisZ);

R = [axisX.'; axisY.'; axisZ.'];

if norm(R * R.' - eye(3), 'fro') > 1e-10 || det(R) < 0
    error('LatticeTowerOptimization:InvalidLocalAxes', ...
        'The element direction-cosine matrix is not right-handed orthogonal.');
end

end


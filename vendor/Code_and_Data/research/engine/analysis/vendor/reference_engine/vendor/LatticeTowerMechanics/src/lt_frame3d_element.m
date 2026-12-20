function element = lt_frame3d_element(xi, xj, section, material, ...
    releaseMask, loadOptions)



if nargin<6,loadOptions=struct();end
[axialScale,transverseScale]=lt_gravity_scales(loadOptions);

delta = xj(:) - xi(:);
L = norm(delta);
R = lt_rotation_matrix(xi, xj);
T = blkdiag(R, R, R, R);

kLocal = lt_frame3d_local(material.E, material.G, ...
    section.Area_mm2, section.I_mm4, section.I_mm4, ...
    section.J_mm4, L);

weightDensity = material.Density * material.Gravity;
qGlobal = [0; 0; -weightDensity * section.Area_mm2];
qUnscaled = R * qGlobal;
qAxial = [qUnscaled(1);0;0];
qTransverse = [0;qUnscaled(2:3)];
qLocal = qUnscaled .* [axialScale;transverseScale;transverseScale];
fGravityLocal = lt_consistent_line_load(qLocal, L);
fAxialLocal = lt_consistent_line_load(qAxial,L);
fTransverseLocal = lt_consistent_line_load(qTransverse,L);

[kReleased, fReleased, releaseData] = ...
    lt_condense_releases(kLocal, fGravityLocal, releaseMask);

element.Length = L;
element.R = R;
element.T = T;
element.KLocal = kLocal;
element.FGravityLocal = fGravityLocal;
element.QGravityLocal_N_per_mm = qLocal;
element.QGravityUnscaledLocal_N_per_mm = qUnscaled;
element.QGravityAxialLocal_N_per_mm = qAxial;
element.QGravityTransverseLocal_N_per_mm = qTransverse;
element.FGravityAxialLocal = fAxialLocal;
element.FGravityTransverseLocal = fTransverseLocal;


element.FGravityAxialGlobal = T.' * (releaseData.ElasticTransformation.' * fAxialLocal);
element.FGravityTransverseGlobal = T.' * (releaseData.ElasticTransformation.' * fTransverseLocal);
element.GravityAxialScale = axialScale;
element.GravityTransverseScale = transverseScale;
element.KGlobal = T.' * kReleased * T;
element.FGravityGlobal = T.' * fReleased;
element.ReleaseData = releaseData;

end

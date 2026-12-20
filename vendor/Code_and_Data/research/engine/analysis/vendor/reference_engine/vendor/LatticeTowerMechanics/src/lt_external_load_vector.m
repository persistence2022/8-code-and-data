function force = lt_external_load_vector(model, loadRow, angleRad)




Mxy = loadRow(1);
Mz = loadRow(2);
Fxy = loadRow(3);
Fz = loadRow(4);

Fx = Fxy * cos(angleRad);
Fy = Fxy * sin(angleRad);
Mx = -Mxy * sin(angleRad);
My = Mxy * cos(angleRad);

force = zeros(6 * size(model.Nodes, 1), 1);
masterDofs = 6 * (model.MasterNode - 1) + (1:6);
force(masterDofs) = [Fx; Fy; Fz; Mx; My; Mz];

end


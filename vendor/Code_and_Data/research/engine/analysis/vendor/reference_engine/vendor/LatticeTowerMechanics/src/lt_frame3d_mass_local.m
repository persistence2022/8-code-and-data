function M = lt_frame3d_mass_local(density, A, J, L, formulation)




if any(~isfinite([density,A,J,L])) || any([density,A,J,L] <= 0)
    error('LatticeTowerMechanics:InvalidMassProperty','Mass properties must be positive.');
end
m = density*A*L;
M = zeros(12);
if strcmpi(formulation,'lumped')
    M([1:3,7:9],[1:3,7:9]) = (m/2)*eye(6);
elseif strcmpi(formulation,'consistent')
    M([1,7],[1,7]) = (m/6)*[2,1;1,2];
    M([4,10],[4,10]) = (density*J*L/6)*[2,1;1,2];
    bending = (m/420)*[156,22*L,54,-13*L; ...
        22*L,4*L^2,13*L,-3*L^2;54,13*L,156,-22*L; ...
        -13*L,-3*L^2,-22*L,4*L^2];
    M([2,6,8,12],[2,6,8,12]) = bending;
    signChange = diag([1,-1,1,-1]);
    M([3,5,9,11],[3,5,9,11]) = signChange*bending*signChange;
else
    error('LatticeTowerMechanics:InvalidMassFormulation', ...
        'Mass formulation must be lumped or consistent.');
end
end

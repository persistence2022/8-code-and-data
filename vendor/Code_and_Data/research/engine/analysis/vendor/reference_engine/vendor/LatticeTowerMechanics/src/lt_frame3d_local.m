function k = lt_frame3d_local(E, G, A, Iy, Iz, J, L)



if any([E, G, A, Iy, Iz, J, L] <= 0)
    error('LatticeTowerOptimization:InvalidElementProperty', ...
        'All frame-element properties must be positive.');
end

k = zeros(12, 12);


ka = E * A / L;
k([1, 7], [1, 7]) = ka * [1, -1; -1, 1];


kt = G * J / L;
k([4, 10], [4, 10]) = kt * [1, -1; -1, 1];


c1 = 12 * E * Iz / L^3;
c2 = 6 * E * Iz / L^2;
c3 = 4 * E * Iz / L;
c4 = 2 * E * Iz / L;
index = [2, 6, 8, 12];
k(index, index) = [ ...
     c1,  c2, -c1,  c2; ...
     c2,  c3, -c2,  c4; ...
    -c1, -c2,  c1, -c2; ...
     c2,  c4, -c2,  c3];


c1 = 12 * E * Iy / L^3;
c2 = 6 * E * Iy / L^2;
c3 = 4 * E * Iy / L;
c4 = 2 * E * Iy / L;
index = [3, 5, 9, 11];
k(index, index) = [ ...
     c1, -c2, -c1, -c2; ...
    -c2,  c3,  c2,  c4; ...
    -c1,  c2,  c1,  c2; ...
    -c2,  c4,  c2,  c3];

k = 0.5 * (k + k.');

end


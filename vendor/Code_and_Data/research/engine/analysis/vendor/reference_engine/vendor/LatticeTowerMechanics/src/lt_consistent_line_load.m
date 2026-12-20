function fLocal = lt_consistent_line_load(qLocal, L)



qx = qLocal(1);
qy = qLocal(2);
qz = qLocal(3);
fLocal = zeros(12, 1);

fLocal([1, 7]) = qx * L / 2;

fLocal([2, 8]) = qy * L / 2;
fLocal(6) = qy * L^2 / 12;
fLocal(12) = -qy * L^2 / 12;

fLocal([3, 9]) = qz * L / 2;
fLocal(5) = -qz * L^2 / 12;
fLocal(11) = qz * L^2 / 12;

end


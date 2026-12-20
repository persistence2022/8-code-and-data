function solution = lt_solve_scaled(system, rightHandSide)


R = system.CholeskyFactor;
solution = R \ (R.' \ rightHandSide);

end

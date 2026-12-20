function upper=core_sector_prestress_upper(H,loadCases,left,right)

A=H.A_N(:,:,loadCases);B=H.B_N(:,:,loadCases);C=H.C_N(:,:,loadCases);
v=max(A+B*cosd(left)+C*sind(left),A+B*cosd(right)+C*sind(right));
phase=mod(atan2d(C,B),360);inside=phase>=left-1e-12 & phase<=right+1e-12;
peak=A+hypot(B,C);v(inside)=max(v(inside),peak(inside));
upper=max(0,max(v,[],[2 3])+H.NumericalPadding_N);upper=upper(:);
end

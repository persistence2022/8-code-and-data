function b=beam_beamcolumn_plane(EI,L,P,q)



t=P*L^2/EI;
assert(t<4*pi^2*(1-1e-12),'Beam:UnstableInternalBeamMode',...
 'Segment compression reaches the first fixed-end internal bending mode before condensation.');
F=beam_basis(t,1);A=[F(3),F(4);F(2),F(3)];
assert(rcond(A)>1e-12,'Beam:BeamColumnPole','Local boundary interpolation is singular.');
B=[-1,-L,1,0;0,-L,0,L];C=A\B;
qbar=q*L^4/EI;cq=A\(-qbar*[F(5);F(4)]);
R=zeros(4,4);R(1,:)=EI/L^3*(C(2,:)+t*[0,L,0,0]);
R(2,:)=-EI/L^2*C(1,:);R(3,:)=-R(1,:);
R(4,:)=EI/L^2*(F(1)*C(1,:)+F(2)*C(2,:));
p0=[EI/L^3*cq(2);-EI/L^2*cq(1);-EI/L^3*(cq(2)+qbar);...
 EI/L^2*(F(1)*cq(1)+F(2)*cq(2)+qbar*F(3))];
b.K=(R+R.')/2;b.F=-p0;b.C=C;b.Cq=cq;b.P=P;b.L=L;b.EI=EI;b.t=t;b.qbar=qbar;
b.SymmetryResidual=norm(R-R.','fro')/max(1,norm(R,'fro'));
end

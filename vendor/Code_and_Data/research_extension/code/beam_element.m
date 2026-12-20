function e=beam_element(xi,xj,sec,mat,spring,P,bow)

L=norm(xj-xi);R=lt_rotation_matrix(xi,xj);T=blkdiag(R,R,R,R);
q=R*[0;0;-mat.Density*mat.Gravity*sec.Area_mm2];
K=zeros(12);K([1,7],[1,7])=mat.E*sec.Area_mm2/L*[1,-1;-1,1];
K([4,10],[4,10])=mat.G*sec.J_mm4/L*[1,-1;-1,1];
F=zeros(12,1);F([1,7])=q(1)*L/2;
b=beam_beamcolumn_plane(mat.E*sec.I_mm4,L,P,q(2));
c=beam_beamcolumn_plane(mat.E*sec.I_mm4,L,P,q(3));S=diag([1,-1,1,-1]);
if nargin<7,bow=[0,0,0];end
Fimp=zeros(12,1);
if bow(1)~=0 && P~=0,c=beam_add_initial_sine(c,bow(1),bow(2),bow(3));Fimp([3,5,9,11])=S*c.FImp;end
iy=[2,6,8,12];iz=[3,5,9,11];K(iy,iy)=b.K;K(iz,iz)=S*c.K*S;
F(iy)=b.F;F(iz)=S*c.F;a=beam_joint_operator(K,F,spring);
e=struct('KGlobal',T.'*a.K*T,'FGravityGlobal',T.'*a.F,'KLocal',K,'FGravityLocal',F,...
 'T',T,'R',R,'Length',L,'QGravityLocal_N_per_mm',q,'Joint',a,'PlaneY',b,'PlaneZ',c,'Prestress',P,...
 'FImperfectionLocal',Fimp,'FImperfectionGlobal',T.'*a.H.'*Fimp,'HImperfection',a.LoadFlexibility*Fimp,...
 'SectionEI',mat.E*sec.I_mm4,'AxialStiffness',mat.E*sec.Area_mm2/L,'TorsionStiffness',mat.G*sec.J_mm4/L,'Springs',spring,'Bow',bow);
end

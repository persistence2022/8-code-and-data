function e=beam_element_from_reference(c,P)

L=c.Length;T=c.T;q=c.QGravityLocal_N_per_mm;K=zeros(12);F=zeros(12,1);Fimp=F;
K([1,7],[1,7])=c.AxialStiffness*[1,-1;-1,1];K([4,10],[4,10])=c.TorsionStiffness*[1,-1;-1,1];F([1,7])=q(1)*L/2;
b=beam_beamcolumn_plane(c.SectionEI,L,P,q(2));d=beam_beamcolumn_plane(c.SectionEI,L,P,q(3));S=diag([1,-1,1,-1]);
if c.Bow(1)~=0 && P~=0,d=beam_add_initial_sine(d,c.Bow(1),c.Bow(2),c.Bow(3));Fimp([3,5,9,11])=S*d.FImp;end
iy=[2,6,8,12];iz=[3,5,9,11];K(iy,iy)=b.K;K(iz,iz)=S*d.K*S;F(iy)=b.F;F(iz)=S*d.F;
a=beam_joint_operator(K,F,c.Springs);e=c;e.KGlobal=T.'*a.K*T;e.FGravityGlobal=T.'*a.F;e.KLocal=K;e.FGravityLocal=F;
e.Joint=a;e.PlaneY=b;e.PlaneZ=d;e.Prestress=P;e.FImperfectionLocal=Fimp;
e.FImperfectionGlobal=T.'*a.H.'*Fimp;e.HImperfection=a.LoadFlexibility*Fimp;
end

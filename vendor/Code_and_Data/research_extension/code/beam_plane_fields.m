function [v,m,slope,V]=beam_plane_fields(b,d,x)



F=beam_basis(b.t,x);G=beam_sine_particular(b,x);
if isfield(b,'DPart'),d=d-b.DPart;end
c=b.C*d+b.Cq;
v=d(1)+b.L*d(2)*x+c(1)*F(3,:)+c(2)*F(4,:)+b.qbar*F(5,:)+G(1,:);
slope=(b.L*d(2)+c(1)*F(2,:)+c(2)*F(3,:)+b.qbar*F(4,:)+G(2,:))/b.L;
m=b.EI/b.L^2*(c(1)*F(1,:)+c(2)*F(2,:)+b.qbar*F(3,:)+G(3,:));
V=-b.EI/b.L^3*(-b.t*c(1)*F(2,:)+c(2)*F(1,:)+b.qbar*F(2,:)+G(4,:));
end

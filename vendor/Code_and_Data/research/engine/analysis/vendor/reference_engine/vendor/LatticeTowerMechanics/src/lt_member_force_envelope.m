function e = lt_member_force_envelope(p,q,L)







if isempty(q),q=zeros(3,size(p,2));end
left=lt_section_force_at(p,q,L,0);right=lt_section_force_at(p,q,L,1);
n=size(p,2);if size(q,2)==1,q=repmat(q,1,n);end
e.AxialForce_N=max(abs([left(1,:);right(1,:);p(7,:)]),[],1);
e.CompressionForce_N=max([zeros(1,n);-left(1,:);-right(1,:);-p(7,:)],[],1);
e.ShearForce_N=max([hypot(left(2,:),left(3,:)); ...
    hypot(right(2,:),right(3,:));hypot(p(8,:),p(9,:))],[],1);
e.TorsionMoment_Nmm=max(abs(p([4 10],:)),[],1);
a2=-p(5,:);a3=-p(6,:);b2=-p(3,:)*L;b3=p(2,:)*L;
c2=-q(3,:)*L^2/2;c3=q(2,:)*L^2/2;
scale=max([abs(a2);abs(a3);abs(b2);abs(b3);abs(c2);abs(c3);ones(1,n)],[],1);
a2s=a2./scale;a3s=a3./scale;b2s=b2./scale;b3s=b3./scale;
c2s=c2./scale;c3s=c3./scale;
A=2*(c2s.^2+c3s.^2);B=3*(b2s.*c2s+b3s.*c3s);
C=b2s.^2+b3s.^2+2*(a2s.*c2s+a3s.*c3s);D=a2s.*b2s+a3s.*b3s;
disc=B.^2-3*A.*C;
lo=zeros(1,n);hi=ones(1,n);
possible=A>0 & disc>0;
lo(possible)=max(0,(-B(possible)-sqrt(disc(possible)))./(3*A(possible)));
hi(possible)=min(1,(-B(possible)+sqrt(disc(possible)))./(3*A(possible)));
g=@(t) ((A.*t+B).*t+C).*t+D;
active=possible & lo<hi & g(lo)>0 & g(hi)<0;
idx=find(active);
for it=1:48
    if isempty(idx),break;end
    mid=(lo(idx)+hi(idx))/2;
    val=((A(idx).*mid+B(idx)).*mid+C(idx)).*mid+D(idx);
    positive=val>0;
    lo(idx(positive))=mid(positive);hi(idx(~positive))=mid(~positive);
end
t=(lo+hi)/2;t(~active)=0;
interior=hypot(a2+b2.*t+c2.*t.^2,a3+b3.*t+c3.*t.^2);
leftMoment=hypot(left(5,:),left(6,:));rightMoment=hypot(right(5,:),right(6,:));
storedRight=hypot(p(11,:),p(12,:));
[e.BendingMoment_Nmm,j]=max([leftMoment;rightMoment;storedRight;interior],[],1);
x=[zeros(1,n);ones(2,n);t];
e.BendingCriticalFraction=x(sub2ind(size(x),j,1:n));
e.EndBendingMoment_Nmm=max([leftMoment;storedRight],[],1);
e.BendingCriticalLocation_mm=e.BendingCriticalFraction*L;
e.RightEndConsistencyResidual=max(abs(right-p(7:12,:)),[],1);

e.StressCombinationDescription='separate spatial maxima conservative bound';
end

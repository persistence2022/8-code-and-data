function Kactive=initial_augmented_stability_matrix(C,alpha)


ii=[];jj=[];vv=[];
for e=1:numel(C.Elements)
 c=C.Elements{e};P=alpha*C.Prestress(e);K=zeros(12);
 K([1,7],[1,7])=c.AxialStiffness*[1,-1;-1,1];
 K([4,10],[4,10])=c.TorsionStiffness*[1,-1;-1,1];
 b=beam_beamcolumn_plane(c.SectionEI,c.Length,P,0);S=diag([1,-1,1,-1]);
 K([2,6,8,12],[2,6,8,12])=b.K;
 K([3,5,9,11],[3,5,9,11])=S*b.K*S;
 h=find(isfinite(c.Springs));J=eye(12);B=J(:,h);J(:,h)=0;
 H=diag(c.Springs(h));T=c.T;
 local=[T.'*(J.'*K*J+B*H*B.')*T,T.'*(J.'*K*B-B*H);...
        (B.'*K*J-H*B.')*T,B.'*K*B+H];
 ids=[c.Dofs(:);C.InternalDofs{e}(:)];[cc,rr]=meshgrid(ids,ids);
 ii=[ii;rr(:)];jj=[jj;cc(:)];vv=[vv;local(:)];
end
K=sparse(ii,jj,vv,C.TotalDofs,C.TotalDofs);K=(K+K.')/2;
Kred=C.Constraint.'*K*C.Constraint;Kactive=Kred(C.Active,C.Active);
Kactive=(Kactive+Kactive.')/2;
end

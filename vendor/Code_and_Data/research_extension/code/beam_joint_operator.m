function a=beam_joint_operator(K,F,k)



n=numel(F);h=find(isfinite(k));J=eye(n);B=J(:,h);J(:,h)=0;
if isempty(h)
 a.K=K;a.F=F;a.H=eye(n);a.Hf=zeros(n,1);a.LoadFlexibility=zeros(n);return
end
D=diag(k(h));Khh=B.'*K*B+D;Khd=B.'*K*J-D*B.';
diagv=abs(diag(Khh));s=ones(numel(h),1);s(diagv>0)=1./sqrt(diagv(diagv>0));S=diag(s);
scaled=S*Khh*S;scaled=(scaled+scaled.')/2;ev=eig(scaled);
assert(min(ev)>=-1e-10*max(1,max(abs(ev))),'Beam:UnstableInternalRotation',...
 'Internal beam/joint rotation subspace has negative energy before condensation.');
[~,flag]=chol(scaled);
if flag==0,Inv=S*(scaled\S);else,Inv=S*pinv(scaled,1e-12)*S;end
rhs=[Khd,B.'*F];res=norm(Khh*Inv*rhs-rhs,'fro')/max(1,norm(rhs,'fro'));
assert(res<1e-9,'Beam:JointMechanism','Loaded or coupled singular internal joint coordinate.');
Hh=-Inv*Khd;hf=Inv*(B.'*F);a.H=J+B*Hh;a.Hf=B*hf;
a.LoadFlexibility=B*Inv*B.';
a.K=J.'*K*J+B*D*B.'-Khd.'*Inv*Khd;
a.K=(a.K+a.K.')/2;a.F=J.'*F-Khd.'*Inv*(B.'*F);a.CompatibilityResidual=res;
end

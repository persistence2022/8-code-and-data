function M=pred_fit(X,y,family,lambda,basis)

assert(all(isfinite(X),'all')&&all(isfinite(y)),'Prediction:FiniteFit','Training values must be finite.');
w=pred_group_weights(family);mu=sum(X.*w,1);scale=sqrt(sum((X-mu).^2.*w,1));
scale(scale<1e-12)=1;Z=(X-mu)./scale;D=pred_basis(Z,basis);
penalty=lambda*eye(size(D,2));penalty(1,1)=0;
beta=(D'*(D.*w)+penalty)\(D'*(y(:).*w));
M=struct('Mean',mu,'Scale',scale,'Beta',beta,'Lambda',lambda,'Basis',string(basis), ...
 'TrainingFamilies',unique(string(family)),'TrainingRowCount',size(X,1));
end

function G=beam_sine_particular(b,x)

if ~isfield(b,'Sine'),G=zeros(4,numel(x));return;end
w=b.Sine.Omega;p=b.Sine.Phase;e=b.Sine.Amplitude;
if abs(w*w-b.t)>1e-5*max([1,w*w,abs(b.t)])
 A=e*b.t/(w*w-b.t);s=sin(p+w*x);c=cos(p+w*x);
 G=A*[s;w*c;-w*w*s;-w^3*c];
else

 persistent nodes weights
 if isempty(nodes)
  n=20;beta=(1:n-1)./sqrt(4*(1:n-1).^2-1);[V,D]=eig(diag(beta,1)+diag(beta,-1));
  [nodes,ix]=sort(diag(D));weights=2*V(1,ix).^2;
 end
 G=zeros(4,numel(x));
 for j=1:numel(x)
  s=(nodes.'+1)*x(j)/2;F=beam_basis(b.t,x(j)-s);
  qbar=e*b.t*w*w*sin(p+w*s);G(:,j)=F([4,3,2,1],:)*(qbar.*weights*x(j)/2).';
 end
end
end

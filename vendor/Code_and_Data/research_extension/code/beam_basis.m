function F=beam_basis(t,x)



assert(isscalar(t)&&isfinite(t)&&abs(t)<100,'Beam:BasisRange');
x=x(:).';F=zeros(5,numel(x));
for n=0:4
 term=x.^n/factorial(n);F(n+1,:)=term;
 for j=1:70
  term=term.*(-t*x.^2)/((n+2*j-1)*(n+2*j));F(n+1,:)=F(n+1,:)+term;
  if max(abs(term))<eps*max(1,max(abs(F(n+1,:)))),break;end
 end
end
end

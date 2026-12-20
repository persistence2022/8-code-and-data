function D=pred_basis(Z,basis)
D=[ones(size(Z,1),1) Z];
if string(basis)=="quadratic"
 for i=1:size(Z,2)
  for j=i:size(Z,2),D(:,end+1)=Z(:,i).*Z(:,j);end
 end
elseif string(basis)~="linear",error('Prediction:Basis','Unknown basis.');end
end

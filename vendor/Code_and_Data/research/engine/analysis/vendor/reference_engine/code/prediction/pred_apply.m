function y=pred_apply(M,X)
assert(size(X,2)==numel(M.Mean),'Prediction:FeatureWidth','Feature width changed.');
y=nan(size(X,1),1);ok=all(isfinite(X),2);
y(ok)=pred_basis((X(ok,:)-M.Mean)./M.Scale,M.Basis)*M.Beta;
end

function w=pred_group_weights(family)
family=string(family(:));[~,~,g]=unique(family);count=accumarray(g,1);
w=1./count(g);w=w/sum(w);
end

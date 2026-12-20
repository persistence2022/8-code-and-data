function [force, moment, forceScale, momentScale] = lt_nodal_resultants(vectors, nodes)



fx=vectors(1:6:end,:); fy=vectors(2:6:end,:); fz=vectors(3:6:end,:);
mx=vectors(4:6:end,:); my=vectors(5:6:end,:); mz=vectors(6:6:end,:);
x=nodes(:,1); y=nodes(:,2); z=nodes(:,3);
force=[sum(fx,1).',sum(fy,1).',sum(fz,1).'];
moment=[sum(mx+y.*fz-z.*fy,1).',sum(my+z.*fx-x.*fz,1).', ...
    sum(mz+x.*fy-y.*fx,1).'];
forceScale=max(1,sum(sqrt(fx.^2+fy.^2+fz.^2),1).');
absoluteMoment=[sum(abs(mx)+abs(y.*fz)+abs(z.*fy),1).', ...
    sum(abs(my)+abs(z.*fx)+abs(x.*fz),1).', ...
    sum(abs(mz)+abs(x.*fy)+abs(y.*fx),1).'];
characteristicLength=max(1,norm(max(nodes,[],1)-min(nodes,[],1)));
momentScale=max([ones(size(forceScale)),vecnorm(absoluteMoment,2,2), ...
    characteristicLength*forceScale],[],2);
end

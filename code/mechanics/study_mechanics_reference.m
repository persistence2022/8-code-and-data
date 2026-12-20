function [P,audit]=study_mechanics_reference(E,lc,angle)
sys=beam_assemble(E,E.OriginalIDs);gamma=E.Cfg.Load.Matrix(lc,5);
f=lt_external_load_vector(E.Model,E.Cfg.Load.Matrix(lc,:),deg2rad(angle))+gamma*sys.FGravity;
[u,audit]=lt_solve_loads(sys,f,E.Cfg);P=zeros(numel(sys.ElementCache),1);
for j=1:numel(P)
 c=sys.ElementCache{j};p=beam_recover_linear(c,u(c.Dofs),gamma);P(j)=(p(1)-p(7))/2;
end
end

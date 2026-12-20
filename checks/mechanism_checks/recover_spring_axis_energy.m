function a=recover_spring_axis_energy(E,s,P)


sys=beam_assemble(E,E.OriginalIDs);full=s.FullModes(:,1);nd=6*size(E.Model.Nodes,1);next=nd;
gp=[.06943184420297371 .33000947820757187 .6699905217924281 .9305681557970262];
gw=[.1739274225687269 .3260725774312731 .3260725774312731 .1739274225687269];S=diag([1 -1 1 -1]);
spring2=0;spring3=0;axial=0;torsion=0;unitGeo=zeros(numel(sys.ElementCache),1);
for e=1:numel(sys.ElementCache)
 c=sys.ElementCache{e};h=find(isfinite(c.Springs));inner=next+(1:numel(h));next=next+numel(h);
 joint=c.T*full(c.Dofs);d=joint;d(h)=full(inner);rel=joint(h)-full(inner);se=.5*c.Springs(h).'.*rel.^2;
 spring2=spring2+sum(se(ismember(h,[5 11])));spring3=spring3+sum(se(ismember(h,[6 12])));
 axial=axial+.5*c.AxialStiffness*(d(1)-d(7))^2;torsion=torsion+.5*c.TorsionStiffness*(d(4)-d(10))^2;
 L=c.Length;D1=[(-6*gp+6*gp.^2)/L;1-4*gp+3*gp.^2;(6*gp-6*gp.^2)/L;-2*gp+3*gp.^2].';
 dy=D1*d([2 6 8 12]);dz=D1*S*d([3 5 9 11]);unitGeo(e)=.5*L*(gw*(dy.^2+dz.^2));
end
bend=sum(s.MaterialBendingEnergy(:,1));total=bend+axial+torsion+spring2+spring3;geo=P(:).'*unitGeo;
balance=abs(total-s.Factors(1)*geo)/max(eps,total);
assert(geo>0&&balance<1e-5,'study:EnergyBalance','Positive-root spectral energy balance must close.');
a=struct('SpringM2Energy',spring2,'SpringM3Energy',spring3,'BendingEnergy',bend,'AxialEnergy',axial,'TorsionEnergy',torsion,...
 'TotalPositiveElasticEnergy',total,'SignedGeometricCoefficient',geo,'EnergyBalanceRelativeError',balance,...
 'DirectLogSensitivityM2',spring2/total,'DirectLogSensitivityM3',spring3/total,'UnitSegmentGeometricEnergy',unitGeo,...
 'RelativeSpectralGap12',(s.Factors(2)-s.Factors(1))/s.Factors(1),...
 'Meaning','Simple-root fixed-force log sensitivity equals each spring-axis energy divided by total positive elastic energy; distinct from material-bending polarization.');
end

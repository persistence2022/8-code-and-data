function detail = test_member_strength_stability()

cfg=lt_default_config();cfg.Analysis.MemberForceCheck='whole-member-uniform';
cfg.Design.StabilityEquation='conservative-resultant';
cfg.Design.IncludeShearTorsion=true;
sections=lt_section_library(cfg);
section=sections(find(sections.D_mm==800 & sections.T_mm==16,1),:);
L=10000;ro=section.D_mm/2;ri=ro-section.T_mm;
cs=(ro^2+ro*ri+ri^2)/(3*section.I_mm4);
V=2e5;T=9e7;

p=zeros(12,1);p(2)=V;p(8)=-V;p(12)=V*L;
shear=lt_check_element_batch(p,section,L,3,cfg,zeros(3,1));
assert(abs(shear.ShearStressUpperBound_MPa/(cs*V)-1)<1e-12);
p=zeros(12,1);p(4)=T;p(10)=-T;
torsion=lt_check_element_batch(p,section,L,3,cfg,zeros(3,1));
assert(abs(torsion.ShearStressUpperBound_MPa/(T*ro/section.J_mm4)-1)<1e-12);
assert(abs(torsion.Strength/(sqrt(3)*T*ro/section.J_mm4/section.FDesign_MPa)-1)<1e-12);

rng(16092026,'twister');n=24;q=2*randn(3,n);
FI=2e5*randn(3,n);MI=2e8*randn(3,n);
FJ=-FI-q*L;
MJ=-MI-cross(repmat([L;0;0],1,n),FJ,1) ...
    -cross(repmat([L^2/2;0;0],1,n),q,1);
p=[FI;MI;FJ;MJ];
check=lt_check_element_batch(p,section,L,3,cfg,q);
phi=linspace(0,2*pi,361);y=ro*cos(phi);z=ro*sin(phi);
largestRatio=0;
for t=linspace(0,1,101)

    x=t*L;Fcut=-FI-q*x;
    Mcut=-MI-cross(repmat([x;0;0],1,n),Fcut,1) ...
        -cross(repmat([x^2/2;0;0],1,n),q,1);
    sigma=Fcut(1,:).'/section.Area_mm2 ...
        +Mcut(2,:).'*z/section.I_mm4-Mcut(3,:).'*y/section.I_mm4;



    tau2=cs*Fcut(2,:).'-Mcut(1,:).'*z/section.J_mm4;
    tau3=cs*Fcut(3,:).'+Mcut(1,:).'*y/section.J_mm4;
    vm=sqrt(sigma.^2+3*(tau2.^2+tau3.^2));
    ratio=max(vm,[],2)./check.EquivalentStressUpperBound_MPa.';
    largestRatio=max(largestRatio,max(ratio));
    assert(all(ratio<=1+1e-11));
end

Ncr=pi^2*cfg.Material.E*section.I_mm4/L^2;
fractions=[.8,.95,.99,.999,.9999,1-1e-8,1,1.001];
N=Ncr*fractions;M=1e8;p=zeros(12,numel(N));
p(1,:)=N;p(7,:)=-N;p(5,:)=-M;p(11,:)=M;
near=lt_check_element_batch(p,section,L,1,cfg,zeros(3,1));
valid=fractions<1;
denominator=1-N(valid)/Ncr;
expected=N(valid)/(near.Phi*section.Area_mm2*section.FDesign_MPa) ...
    +M./(section.W_mm3*section.FDesign_MPa*denominator);
assert(max(abs(near.Stability(valid)./expected-1))<1e-12);
assert(all(diff(near.Stability(valid))>0));
assert(near.Stability(6)>near.Stability(5)*1000);
assert(all(isinf(near.Stability(~valid))));
assert(abs(near.NEuler_N/Ncr-1)<1e-12);
assert(abs(near.Lambda-L/section.RadiusGyration_mm)<1e-12);
twice=lt_check_element_batch(p(:,1),section,2*L,1,cfg,zeros(3,1));
assert(abs(twice.NEuler_N/(Ncr/4)-1)<1e-12);
assert(abs(twice.Lambda/(2*near.Lambda)-1)<1e-12);


tinyAxial=[-1e-8,-1e-12,0,1e-12,1e-8];
pTiny=zeros(12,numel(tinyAxial));pTiny(1,:)=tinyAxial;
pTiny(7,:)=-tinyAxial;pTiny(5,:)=-M;pTiny(11,:)=M;
tiny=lt_check_element_batch(pTiny,section,L,1,cfg,zeros(3,1));
pureBending=M/(section.W_mm3*section.FDesign_MPa);
assert(all(tiny.Stability>0));
assert(max(abs(tiny.Stability/pureBending-1))<1e-12);
detail=sprintf('shear/torsion and 24 sampled spatial/fibre bounds verified (max ratio %.6g); Euler amplification remains unbounded below Ncr; physical length preserved',largestRatio);
end

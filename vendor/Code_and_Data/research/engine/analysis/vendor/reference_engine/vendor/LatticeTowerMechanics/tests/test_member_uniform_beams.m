function detail = test_member_uniform_beams()

cfg=lt_default_config(); cfg.Analysis.MemberForceCheck='whole-member-uniform';
cfg.Design.StabilityEquation='conservative-resultant';
cfg.Design.IncludeShearTorsion=false;
sections=lt_section_library(cfg);
section=sections(find(sections.D_mm==800 & sections.T_mm==16,1),:);
L=10000; gamma=1.35;
w=cfg.Material.Density*cfg.Material.Gravity*section.Area_mm2*gamma;
q=[0;0;-w]; errors=zeros(3,1);
for mode=1:3
    release=false(1,12);
    if mode==1,release([5,11])=true;end
    element=lt_frame3d_element([0,0,0],[L,0,0],section,cfg.Material,release);
    u=zeros(12,1);
    if mode==3
        u(7:12)=element.KGlobal(7:12,7:12) ...
            \ (gamma*element.FGravityGlobal(7:12));
    end
    p=lt_recover_element_force_batch(element,u,gamma);
    actual=lt_member_force_envelope(p,q,L);
    check=lt_check_element_batch(p,section,L,3,cfg,q);
    if mode==1
        expected=w*L^2/8; midpoint=-expected;
        expectedReaction=w*L/2;
        assert(abs(actual.BendingCriticalFraction-.5)<1e-12);
        assert(max(abs(p([5,11])))<1e-8);
    elseif mode==2
        expected=w*L^2/12; midpoint=-w*L^2/24;
        expectedReaction=w*L/2;
        assert(min(abs(actual.BendingCriticalFraction-[0,1]))<1e-12);
    else
        expected=w*L^2/2; midpoint=w*L^2/8;
        expectedReaction=w*L;
        assert(actual.BendingCriticalFraction==0);
        assert(max(abs(p(7:12)))<1e-7);
    end
    errors(mode)=abs(actual.BendingMoment_Nmm/expected-1);
    assert(errors(mode)<1e-12);
    assert(abs(p(3)/expectedReaction-1)<1e-12);
    middle=lt_section_force_at(p,q,L,.5);
    assert(abs(middle(5)/midpoint-1)<1e-12);
    assert(abs(check.Strength/(expected/section.W_mm3/section.FDesign_MPa)-1)<1e-12);
    assert(check.WholeMemberChecked);
    assert(abs(check.Lambda-L/section.RadiusGyration_mm)<1e-12);
    assert(abs(check.NEuler_N/(pi^2*cfg.Material.E*section.I_mm4/L^2)-1)<1e-12);
    assert(actual.RightEndConsistencyResidual/expected<1e-12);
end

detail=sprintf('simple/fixed/cantilever uniform-load closed forms; maximum moment relative error %.3g',max(errors));
end

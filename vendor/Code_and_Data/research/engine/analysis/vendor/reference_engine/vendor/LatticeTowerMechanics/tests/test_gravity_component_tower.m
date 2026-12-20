function detail = test_gravity_component_tower()


cfg=fixture();model=lt_build_model(cfg);sec=lt_section_library(cfg);
ids=repmat(height(sec),height(model.Groups),1);
scales=[0 0;1 0;0 1;1 1;.65 1.4];
systems=cell(5,1);u=cell(5,1);p=cell(5,1);s=cell(5,1);
external=lt_external_load_vector(model,cfg.Load.Matrix(3,:),deg2rad(23));
gamma=cfg.Load.Matrix(3,5);worst=0;eqWorst=0;
rightWorst=0;rightCase=0;rightMember=0;loadWorst=0;superWorst=0;
rightForceAbsolute=0;rightMomentAbsolute=0;rightToleranceFraction=0;
for k=1:5
    c=cfg;c.Load.GravityAxialScale=scales(k,1);c.Load.GravityTransverseScale=scales(k,2);
    systems{k}=lt_assemble_system(model,sec,ids,c);sys=systems{k};
    if k>1,assert(isequal(sys.K,systems{1}.K));end
    f=external+gamma*sys.FGravity;
    u{k}=lt_solve_loads(sys,f,c);
    p{k}=zeros(12,height(model.Elements));s{k}=zeros(6,height(model.Elements),3);
    for e=1:height(model.Elements)
        el=sys.ElementCache{e};p{k}(:,e)=lt_recover_element_force_batch(el,u{k}(el.Dofs),gamma);
        for j=1:3,s{k}(:,e,j)=lt_section_force_at(p{k}(:,e),gamma*el.QGravityLocal_N_per_mm,el.Length,(j-1)/2);end
        right=s{k}(:,e,3);
        rightError=rel(right,p{k}(7:12,e));
        if rightError>rightWorst,rightWorst=rightError;rightCase=k;rightMember=e;end


        delta=right-p{k}(7:12,e);
        ef=max(abs(delta(1:3)));em=max(abs(delta(4:6)));
        sf=max(1,max(abs(p{k}([1:3 7:9],e))));
        sm=max(1,max(abs(p{k}([4:6 10:12],e))));
        fraction=max(ef/(1e-6+2e-10*sf),em/(1e-3+2e-10*sm));
        rightToleranceFraction=max(rightToleranceFraction,fraction);
        rightForceAbsolute=max(rightForceAbsolute,ef);rightMomentAbsolute=max(rightMomentAbsolute,em);
        assert(all(p{k}(el.ReleaseData.Released,e)==0));
    end
    r=sys.K*u{k}-f;base=zeros(size(r));
    dofs=reshape((6*(model.BaseNodes(:)-1)+(1:6)).',[],1);base(dofs)=r(dofs);
    [bf,bm]=lt_nodal_resultants(base,model.Nodes);[ef,em,fs,ms]=lt_nodal_resultants(f,model.Nodes);
    eqWorst=max(eqWorst,max(norm(bf+ef)/fs,norm(bm+em)/ms));
    expected=scales(k,1)*sys.FGravityAxial+scales(k,2)*sys.FGravityTransverse;
    worst=max(worst,rel(sys.FGravity,expected));
    loadWorst=max(loadWorst,rel(sys.FGravity,expected));
    mass=lt_compute_mass(model,sec,ids,c.Material);
    if k==1,mass0=mass;else,assert(isequal(mass,mass0));end
end
for k=2:5
    a=scales(k,1);b=scales(k,2);
    superWorst=max([superWorst,rel(u{k},u{1}+a*(u{2}-u{1})+b*(u{3}-u{1})), ...
        rel(p{k},p{1}+a*(p{2}-p{1})+b*(p{3}-p{1})), ...
        rel(s{k},s{1}+a*(s{2}-s{1})+b*(s{3}-s{1}))]);
end
worst=max(worst,superWorst);
assert(worst<2e-10,'Right %.12g (case %d member %d); loads %.12g; superposition %.12g',rightWorst,rightCase,rightMember,loadWorst,superWorst);
assert(rightToleranceFraction<1,'Right-cut force %.3g N; moment %.3g Nmm; tolerance fraction %.3g',rightForceAbsolute,rightMomentAbsolute,rightToleranceFraction);
assert(eqWorst<cfg.Analysis.EquilibriumTolerance);

c=cfg;c.Load.GravityAxialScale=.65;c.Load.GravityTransverseScale=1.4;
c.Analysis.StoreAllDisplacements=true;
env=lt_analyze_envelope(model,sec,ids,c,'full');
assert(env.MaximumEquilibriumResidual<cfg.Analysis.EquilibriumTolerance);
angles=lt_load_angles(c);na=numel(angles);
for e=1:height(model.Elements)
    row=env.MemberTable(e,:);a=find(abs(rad2deg(angles)-row.StrengthCriticalAngle_deg)<1e-8,1);
    column=(row.StrengthCriticalLoadCase-1)*na+a;
    el=systems{5}.ElementCache{e};g=c.Load.Matrix(row.StrengthCriticalLoadCase,5);
    local=lt_recover_element_force_batch(el,env.FullDisplacements(el.Dofs,column),g);
    chk=lt_check_element_batch(local,sec(el.SectionID,:),el.Length,model.Elements.MemberClass(e),c,g*el.QGravityLocal_N_per_mm);
    assert(rel(chk.Strength,row.StrengthUtilization)<2e-10);
end
detail=sprintf('%d-member lattice: superposition/load error %.3g; equilibrium %.3g; right-cut absolute errors %.3g N / %.3g Nmm (tolerance fraction %.3g); identical K/mass; scaled ULS controllers reconstructed',height(model.Elements),worst,eqWorst,rightForceAbsolute,rightMomentAbsolute,rightToleranceFraction);
end
function cfg=fixture()
cfg=lt_default_config();cfg.Geometry.Topology=5;cfg.Geometry.Edge=3;cfg.Geometry.Nseg=2;
cfg.Fatigue.Enabled=false;cfg.Frequency.Enabled=false;
cfg.Analysis.AngleMode='custom';cfg.Analysis.CustomAnglesDeg=[13 47];
cfg=lt_validate_config(cfg);
end
function e=rel(a,b)
e=max(abs(a-b),[],'all')/max(1,max(abs(b),[],'all'));
end

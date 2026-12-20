function detail = test_gravity_component_regression()

cfg=lt_default_config(); sec=lt_section_library(cfg); sec=sec(round(height(sec)/2),:);
directions=[5000 0 0;0 0 5000;3000 2000 4000;-2400 1700 3200];
masks=false(3,12);masks(2,[5 6 11 12])=true;masks(3,[5 6])=true;
worst=0;nExact=0;
for i=1:size(directions,1)
    xi=[0 0 0];xj=directions(i,:);L=norm(xj);
    R=lt_rotation_matrix(xi,xj);T=blkdiag(R,R,R,R);
    k=lt_frame3d_local(cfg.Material.E,cfg.Material.G,sec.Area_mm2, ...
        sec.I_mm4,sec.I_mm4,sec.J_mm4,L);
    q=R*[0;0;-cfg.Material.Density*cfg.Material.Gravity*sec.Area_mm2];
    f=lt_consistent_line_load(q,L);
    for j=1:size(masks,1)
        [kc,fc,rd]=lt_condense_releases(k,f,masks(j,:));
        a=lt_frame3d_element(xi,xj,sec,cfg.Material,masks(j,:));
        b=lt_frame3d_element(xi,xj,sec,cfg.Material,masks(j,:),cfg.Load);
        assert(isequal(a.KLocal,k) && isequal(a.KGlobal,T.'*kc*T));
        assert(isequal(a.FGravityLocal,f) && isequal(a.FGravityGlobal,T.'*fc));
        assert(isequal(a.QGravityLocal_N_per_mm,q));
        assert(isequal(a.ReleaseData.Fh,rd.Fh));
        assert(isequal(a,b));nExact=nExact+1;
        worst=max(worst,rel(a.FGravityGlobal,a.FGravityAxialGlobal+a.FGravityTransverseGlobal));
    end
end
legacy=cfg;legacy.Load=rmfield(legacy.Load,{'GravityAxialScale','GravityTransverseScale'});
legacy=lt_validate_config(legacy);
assert(legacy.Load.GravityAxialScale==1 && legacy.Load.GravityTransverseScale==1);
for v={-1,NaN,Inf,[1 2],1+1i}
    bad=cfg.Load;bad.GravityAxialScale=v{1};caught=false;
    try,lt_gravity_scales(bad);catch,caught=true;end
    assert(caught,'Invalid scale accepted.');
end

xi=[0 0 0];xj=[3000 0 4000];L=5000;
for scales=[1 0;0 1;.6 1.4].'
    opt=cfg.Load;opt.GravityAxialScale=scales(1);opt.GravityTransverseScale=scales(2);
    a=lt_frame3d_element(xi,xj,sec,cfg.Material,false(1,12),opt);q=a.QGravityLocal_N_per_mm;
    for support=1:3
        ul=zeros(12,1);
        if support==1
            free=[5 6 7 11 12];ul(free)=a.KLocal(free,free)\a.FGravityLocal(free);
        elseif support==3
            free=7:12;ul(free)=a.KLocal(free,free)\a.FGravityLocal(free);
        end
        p=lt_recover_element_force_batch(a,a.T.'*ul,1);
        for t=[0 .2 .5 .8 1]
            x=t*L;s=lt_section_force_at(p,q,L,t);
            if support==1
                expected=[q(1)*(L-x);q(3)*x*(L-x)/2;-q(2)*x*(L-x)/2];
            elseif support==2
                expected=[q(1)*(L/2-x);q(3)*(x*(L-x)/2-L^2/12);-q(2)*(x*(L-x)/2-L^2/12)];
            else
                expected=[q(1)*(L-x);-q(3)*(L-x)^2/2;q(2)*(L-x)^2/2];
            end
            err=norm(s([1 5 6])-expected,inf)/max(1,norm(q,inf)*L^2);
            worst=max(worst,err);assert(err<2e-12);
        end
    end

    mask=false(1,12);mask([5 6 11 12])=true;
    ar=lt_frame3d_element(xi,xj,sec,cfg.Material,mask,opt);
    ul=zeros(12,1);ul(7)=q(1)*L^2/(2*cfg.Material.E*sec.Area_mm2);
    p=lt_recover_element_force_batch(ar,ar.T.'*ul,1);
    assert(all(p([5 6 11 12])==0));
    s=lt_section_force_at(p,q,L,.5);
    assert(norm(s([5 6])-[q(3);-q(2)]*L^2/8)<2e-11*max(1,norm(q)*L^2));
end
assert(worst<2e-12);
detail=sprintf('%d exact 1/1 element regressions; 3 supports and released inclined beam; max normalized error %.3g',nExact,worst);
end
function e=rel(a,b)
e=norm(a-b,inf)/max(1,norm(a,inf));
end

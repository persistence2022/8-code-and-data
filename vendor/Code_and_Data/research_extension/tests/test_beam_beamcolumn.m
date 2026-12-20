function T=test_beam_beamcolumn()
EI=206000*1.3e10;L=12000;q=4;rows={};

b=beam_beamcolumn_plane(EI,L,0,q);d=zeros(4,1);d([2,4])=b.K([2,4],[2,4])\b.F([2,4]);
[v,m]=beam_plane_fields(b,d,[0,.5,1]);p=b.K*d-b.F;
rows(end+1,:)={'uniform_pin_moment',abs(m(2)+q*L^2/8)/(q*L^2/8),1e-12};
rows(end+1,:)={'uniform_pin_deflection',abs(v(2)-5*q*L^4/(384*EI))/(5*q*L^4/(384*EI)),1e-12};
rows(end+1,:)={'uniform_pin_end_moments',max(abs(p([2,4])))/(q*L^2),1e-12};

PE=pi^2*EI/(4*L^2);P=.2*PE;Q=1000;b=beam_beamcolumn_plane(EI,L,P,0);
d=zeros(4,1);d(3:4)=b.K(3:4,3:4)\[Q;0];k=sqrt(P/EI);
exact=Q/P*(tan(k*L)/k-L);
rows(end+1,:)={'cantilever_PDelta',abs(d(3)-exact)/exact,1e-12};

b=beam_beamcolumn_plane(EI,L,-P,0);d=zeros(4,1);d(3:4)=b.K(3:4,3:4)\[Q;0];
exact=Q/P*(L-tanh(k*L)/k);rows(end+1,:)={'cantilever_tension',abs(d(3)-exact)/exact,1e-12};

b=beam_beamcolumn_plane(EI,L,0,q);ks=3*EI/L;op=beam_joint_operator(b.K,b.F,[inf;ks;inf;ks]);
beam=op.Hf;[~,m]=beam_plane_fields(b,beam,[0,.5,1]);
expectedEnd=q*L^2/12*(3/(3+2));
rows(end+1,:)={'spring_uniform_end_moment',abs(m(1)-expectedEnd)/expectedEnd,1e-12};
op0=beam_joint_operator(b.K,b.F,[inf;0;inf;0]);opInf=beam_joint_operator(b.K,b.F,inf(4,1));
pinForce=b.K*op0.Hf-b.F;
rows(end+1,:)={'spring_pin_end_moment',norm(pinForce([2,4]))/(q*L^2),1e-12};
rows(end+1,:)={'spring_rigid_operator',norm(opInf.K-b.K,'fro')/norm(b.K,'fro'),1e-12};

for beta=[.2,.6,.9]
 P=beta*pi^2*EI/L^2;e0=L/1000;b=beam_beamcolumn_plane(EI,L,P,0);
 b=beam_add_initial_sine(b,e0,pi,0);d=zeros(4,1);d([2,4])=b.K([2,4],[2,4])\b.FImp([2,4]);
 x=linspace(0,1,51);[v,m]=beam_plane_fields(b,d,x);exact=beta/(1-beta)*e0*sin(pi*x);
 p=b.K*d-b.FImp;
 rows(end+1,:)={sprintf('sine_pin_%.1f_displacement',beta),max(abs(v-exact))/max(exact),1e-11};
 rows(end+1,:)={sprintf('sine_pin_%.1f_increment_moment',beta),max(abs(m+EI/L^2*pi^2*exact))/max(abs(m)),1e-11};
 rows(end+1,:)={sprintf('sine_pin_%.1f_zero_transverse_reaction',beta),norm(p)/(P*e0/L),1e-11};
end

b=beam_beamcolumn_plane(EI,L,pi^2*EI/L^2,0);b=beam_add_initial_sine(b,L/1000,pi,0);
[v,m]=beam_plane_fields(b,zeros(4,1),[0,1]);
rows(end+1,:)={'sine_resonance_fixed_end_values',max(abs(v))/L,1e-11};
rows(end+1,:)={'sine_resonance_finite',double(any(~isfinite([v,m,b.FImp.']))),0};
for t=[4*pi^2,40,50,80]
 rejected=false;try,beam_beamcolumn_plane(EI,L,t*EI/L^2,0);catch ME,rejected=strcmp(ME.identifier,'Beam:UnstableInternalBeamMode');end
 rows(end+1,:)={sprintf('internal_fixed_end_mode_rejected_%.8g',t),double(~rejected),0};
end
T=cell2table(rows,'VariableNames',{'Test','Error','Tolerance'});T.Pass=T.Error<=T.Tolerance;
disp(T);assert(all(T.Pass),'Beam:BenchmarkFailure');
end

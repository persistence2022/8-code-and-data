function detail = test_member_extrema_roots()



rng(20260915,'twister'); n=640; L=13750;
scales=10.^(-8+22*rand(1,n));
coeff=randn(6,n).*scales;
coeff(:,1)=[0;4;-4;0;-3;3];
coeff(3,2:20)=0; coeff(6,2:20)=0;
coeff([2,3,5,6],21)=0;
a2=coeff(1,:);b2=coeff(2,:);c2=coeff(3,:);
a3=coeff(4,:);b3=coeff(5,:);c3=coeff(6,:);
q=[randn(1,n);2*c3/L^2;-2*c2/L^2];
FI=[1e5*randn(1,n);b3/L;-b2/L];
MI=[1e7*randn(1,n);-a2;-a3];
FJ=-FI-q*L;
MJ=-MI-cross(repmat([L;0;0],1,n),FJ,1) ...
    -cross(repmat([L^2/2;0;0],1,n),q,1);
p=[FI;MI;FJ;MJ];
actual=lt_member_force_envelope(p,q,L);
tDense=linspace(0,1,4097); maxRootError=0; maxDenseGap=0; insideCount=0;
for i=1:n
    scale=max(abs(coeff(:,i)));
    p2=[c2(i),b2(i),a2(i)]/scale;
    p3=[c3(i),b3(i),a3(i)]/scale;
    squared=conv(p2,p2)+conv(p3,p3);
    critical=roots(polyder(squared));
    critical=real(critical(abs(imag(critical))<1e-9 ...
        & real(critical)>0 & real(critical)<1));
    candidates=[0;1;critical(:)];
    candidateValues=hypot(polyval(p2,candidates),polyval(p3,candidates))*scale;
    expected=max(candidateValues);
    error=abs(actual.BendingMoment_Nmm(i)/expected-1);
    maxRootError=max(maxRootError,error);
    assert(error<1e-10,'All-root reference mismatch in member sample %d: %.3g',i,error);
    dense=max(hypot(polyval(p2,tDense),polyval(p3,tDense)))*scale;
    gap=(actual.BendingMoment_Nmm(i)-dense)/expected;
    assert(gap>=-1e-10 && gap<1e-5);
    maxDenseGap=max(maxDenseGap,gap);
    position=actual.BendingCriticalFraction(i);
    atReported=hypot(polyval(p2,position),polyval(p3,position))*scale;
    assert(abs(atReported/expected-1)<1e-10);
    insideCount=insideCount+(position>0 && position<1);
end
assert(insideCount>=10);
assert(abs(actual.BendingCriticalFraction(1)-.5)<1e-12);
assert(abs(actual.BendingMoment_Nmm(1)-1.25)<1e-12);
right=lt_section_force_at(p,q,L,1);
forceScale=max(1,max(abs(p(7:12,:)),[],1));
assert(max(max(abs(right-p(7:12,:)),[],1)./forceScale)<1e-11);

commonQ=[.7;-1.1;2.3];
FI=FI(:,1:7);MI=MI(:,1:7);FJ=-FI-commonQ*L;
MJ=-MI-cross(repmat([L;0;0],1,7),FJ,1) ...
    -repmat(cross([L^2/2;0;0],commonQ),1,7);
pCommon=[FI;MI;FJ;MJ];
oneQ=lt_member_force_envelope(pCommon,commonQ,L);
manyQ=lt_member_force_envelope(pCommon,repmat(commonQ,1,7),L);
assert(max(abs(oneQ.BendingMoment_Nmm-manyQ.BendingMoment_Nmm))==0);

zeroP=zeros(12,3);
emptyQ=lt_member_force_envelope(zeroP,[],L);
explicitQ=lt_member_force_envelope(zeroP,zeros(3,3),L);
assert(isequal(emptyQ.BendingMoment_Nmm,explicitQ.BendingMoment_Nmm));
assert(all(emptyQ.RightEndConsistencyResidual==0));
detail=sprintf('640 equilibrium-consistent biaxial fields, %d interior peaks; max roots error %.3g; max 4097-grid gap %.3g', ...
    insideCount,maxRootError,maxDenseGap);
end

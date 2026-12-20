function detail=test_fatigue_spatial_knee_counterexample()

cfg=lt_default_config(); p=lt_fatigue_options(cfg.Fatigue);
p.SNModel='continuous_two_slope'; p.MeanStressModel='none';
p.SNReferenceCycles=2e6; p.SNKneeCycles=1e7; p.SNHighSlope=3; p.SNLowSlope=5;
p.GammaM=1; p.GammaN=1; p.GammaF=1;
knee=71*(2e6/1e7)^(1/3); t=[0;.5;1];
a=knee*(.95+.1*t); b=knee*(1.15-.1*t);
m=struct('Mean_Nmm',0,'CycleRange_Nmm',1,'Cycles',1000);
d1=lt_fatigue_damage_transfers(a,0,25*ones(3,1),71*ones(3,1),m,p);
d2=lt_fatigue_damage_transfers(b,0,25*ones(3,1),71*ones(3,1),m,p);
normalized=(d1+d2)/(1000/1e7);
assert(abs(normalized(2)-2.331)<1e-12);
assert(abs(max(normalized([1,3]))-2.31525)<1e-12);
assert(normalized(2)>max(normalized([1,3])));
detail=sprintf('Linear-transfer, zero-mean S-N-knee counterexample: interior %.8g vs end max %.8g; end-only underestimates %.5g%%',normalized(2),max(normalized([1,3])),100*(1-max(normalized([1,3]))/normalized(2)));
end

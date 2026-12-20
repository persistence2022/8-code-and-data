function p = lt_fatigue_legacy_options(p)

p = lt_fatigue_options(p);
p.StressModel = 'legacy_unsigned_envelope';
p.MeanStressModel = 'goodman_tension'; p.CompressiveMeanCorrection = false;
p.PermanentMeanModel = 'none'; p.SNModel = 'legacy_rounded';
p.FATLeg_MPa = 71; p.FATOther_MPa = 45;
p.ThicknessExponent = .25; p.ReferenceThickness_mm = 25;
p.UltimateStrength_MPa = 345; p.GammaM = 1.10; p.GammaN = 1.15; p.GammaF = 1;
p.ReferenceMoment_Nmm = 1e10;
p.SNReferenceCycles = 2e6; p.SNKneeCycles = 1e7;
p.SNHighSlope = 3; p.SNLowSlope = 5; p.MarkovCachePolicy = 'hash';
end

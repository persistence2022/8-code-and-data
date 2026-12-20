function detail = test_fatigue_sn_reference()
c = lt_default_config(); p = lt_fatigue_options(c.Fatigue);
p.SNModel = 'continuous_two_slope';
p.SNReferenceCycles = 2e6; p.SNKneeCycles = 1e7;
p.SNHighSlope = 3; p.SNLowSlope = 5; p.ThicknessExponent = .25;
p.ReferenceThickness_mm = 25; p.GammaM = 1; p.GammaN = 1; p.GammaF = 1;
fat = [45 71 90]; life = lt_fatigue_sn_life(fat, 25, fat, p);
assert(all(abs(life - 2e6) < 1e-8));
knee = fat * (2e6 / 1e7)^(1 / 3);
assert(all(abs(lt_fatigue_sn_life(knee, 25, fat, p) / 1e7 - 1) < 1e-14));
left = lt_fatigue_sn_life(knee * (1 - 1e-9), 25, fat, p);
right = lt_fatigue_sn_life(knee * (1 + 1e-9), 25, fat, p);
assert(all(abs(left ./ right - 1) < 1e-7));
thick = lt_fatigue_sn_life(100, 50, 71, p);
base = lt_fatigue_sn_life(100, 25, 71, p);
thin = lt_fatigue_sn_life(100, 12.5, 71, p);
assert(abs(thick / base - 2^(-.75)) < 1e-14 && thin == base);
ends = lt_fatigue_sn_life([0 inf], 25, 71, p);
assert(isinf(ends(1)) && ends(2) == 0);
legacy = lt_fatigue_legacy_options(p); legacy.GammaM = 1; legacy.GammaN = 1;
l = lt_fatigue_sn_life([20 100], 25, 71, legacy);
assert(abs(l(1) / (10^15.091 * 20^-5) - 1) < 1e-14);
assert(abs(l(2) / (10^11.855 * 100^-3) - 1) < 1e-14);
detail = "FAT45/71/90 reference, both slopes, continuous knee, thickness and legacy constants verified";
end

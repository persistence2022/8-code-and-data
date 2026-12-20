function pred_validate_targets(T)

assert(all(ismember(double(T.TargetTrusted),[0 1])),'Prediction:TargetFlag','TargetTrusted must be logical or 0/1.');
ok=logical(T.TargetTrusted);
assert(all(isfinite(T.BestVerifiedMassA_kg(ok)) & T.BestVerifiedMassA_kg(ok)>0 & ...
 isfinite(T.BestVerifiedMassB_kg(ok)) & T.BestVerifiedMassB_kg(ok)>0),'Prediction:QualifiedMass','Qualified targets require two positive finite masses.');
expected=2*(T.BestVerifiedMassA_kg(ok)-T.BestVerifiedMassB_kg(ok))./ ...
 (T.BestVerifiedMassA_kg(ok)+T.BestVerifiedMassB_kg(ok));
assert(all(isfinite(T.ObservedMargin(ok)))&&all(abs(expected-T.ObservedMargin(ok))<=1e-12), ...
 'Prediction:MarginDefinition','Qualified targets differ from the signed normalized mass formula.');
end

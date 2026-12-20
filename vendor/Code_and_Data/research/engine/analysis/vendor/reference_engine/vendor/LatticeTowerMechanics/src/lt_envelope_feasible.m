function [isFeasible, status] = lt_envelope_feasible(envelope, cfg)


tolerance = cfg.Optimization.GrowTolerance;
structuralLimit = cfg.Design.UtilizationTarget * (1 + tolerance);
ratioLimit = 1 + tolerance;

status.MaxStructuralUtilization = envelope.MaxUtilization;
status.StructuralLimit = structuralLimit;
status.MaxDoverTRatio = envelope.MaxDoverTRatio;
status.MaxFatigueDamage = envelope.MaxFatigueDamage;
status.FatigueLimit = cfg.Fatigue.AllowableDamage;
status.DisplacementConstraintRatio = envelope.DisplacementConstraintRatio;
status.FirstFrequency_Hz = envelope.Modal.FirstFrequency_Hz;
status.FrequencyConstraintRatio = envelope.Modal.ConstraintRatio;
status.MaxConstraintRatio = envelope.MaxConstraintRatio;
status.StructuralFeasible = envelope.MaxUtilization <= structuralLimit;
status.DoverTFeasible = envelope.MaxDoverTRatio <= ratioLimit;
status.FatigueFeasible = envelope.MaxFatigueDamage <= ...
    cfg.Fatigue.AllowableDamage * (1 + tolerance);
status.DisplacementFeasible = envelope.DisplacementConstraintRatio ...
    <= ratioLimit;
status.FrequencyFeasible = envelope.Modal.ConstraintRatio <= ratioLimit;
isFeasible = status.StructuralFeasible && status.DoverTFeasible ...
    && status.FatigueFeasible && status.DisplacementFeasible ...
    && status.FrequencyFeasible;
status.Feasible = isFeasible;

end

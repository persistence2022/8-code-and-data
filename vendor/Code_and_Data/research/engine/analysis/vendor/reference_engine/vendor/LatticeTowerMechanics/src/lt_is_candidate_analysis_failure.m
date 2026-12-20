function tf = lt_is_candidate_analysis_failure(exception)






if ~isa(exception, 'MException')
    error('LatticeTowerOptimization:InvalidException', ...
        'Candidate-failure classification requires an MException.');
end

allowed = { ...
    'LatticeTowerOptimization:ZeroStiffnessModel', ...
    'LatticeTowerOptimization:LoadedMechanism', ...
    'LatticeTowerOptimization:StructuralMechanism', ...
    'LatticeTowerOptimization:IllConditionedModel', ...
    'LatticeTowerOptimization:NonfiniteSolution'};
tf = any(strcmp(exception.identifier, allowed));

end

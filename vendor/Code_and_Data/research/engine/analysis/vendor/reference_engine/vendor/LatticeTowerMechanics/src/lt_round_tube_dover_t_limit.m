function limit = lt_round_tube_dover_t_limit(section, cfg)


switch upper(char(cfg.Design.RoundTubeSectionClass))
    case 'A'
        coefficient = 50;
    case 'B'
        coefficient = 70;
    case 'C'
        coefficient = 90;
    case 'D'
        coefficient = 100;
    otherwise
        error('LatticeTowerOptimization:InvalidRoundTubeSectionClass', ...
            'RoundTubeSectionClass must be A, B, C, or D.');
end
epsilonSquared = 235 / section.Fy_MPa;
limit = coefficient * epsilonSquared;

end

function compareMetCost(resultWalking, resultWalkingExo)
    % Metabolic cost of normal Walking
    [metCost_normal, ~, ~, metRate_normal, CoT] = resultWalking.problem.getMetabolicCost(resultWalking.X);
    fprintf('metCost Normal Walking: %4.3f\n', metCost_normal);
    fprintf('metRate Normal Walking: %4.3f\n', metRate_normal);
    % Metabolic cost of exoskeleton walking
    [metCost_exo, ~, ~, metRate_exo, CoT_exo] = resultWalkingExo.problem.getMetabolicCost(resultWalkingExo.X);
    fprintf('metCost Exo Walking: %4.3f\n', metCost_exo);
    fprintf('metRate Exo Walking: %4.3f\n', metRate_exo);

    fprintf('Energy conservation: %4.3f\n', (1 - (metCost_exo / metCost_normal)) * 100);
end
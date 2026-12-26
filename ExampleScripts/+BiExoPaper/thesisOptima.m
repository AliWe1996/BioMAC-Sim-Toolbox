function T = thesisOptima(cfg)
%THESISOPTIMA Best converged controller of every thesis BO run (7 participants x 4 seeds).
%   Read from results_final/ParN/bilevel_log_BO_seed*.csv. Costs > maxPlausibleCost
%   are excluded. Note: logged costs were obtained WITHOUT exo mass.
rows = {};
for P = cfg.participants
    for s = cfg.seeds
        f = fullfile(cfg.paths.thesis, sprintf('Par%d', P.num), sprintf('bilevel_log_BO_seed%d.csv', s));
        L = readtable(f, 'Delimiter', ';');
        L = L(L.converged == 1 & L.metCost < cfg.inner.maxPlausibleCost, :);
        [c, i] = min(L.metCost);
        th = [L.skewDorsi(i) L.skewPlantar(i) L.concDorsi(i) L.concPlantar(i)];
        rows(end+1,:) = {string(P.id), s, th, c, s == P.deployedSeed, height(L)}; %#ok<AGROW>
    end
end
T = cell2table(rows, 'VariableNames', {'owner','seed','theta','loggedCost','deployed','nConverged'});
if iscell(T.theta), T.theta = cell2mat(T.theta); end
% clip into the evaluation bounds (thesis allowed concPlantar up to 1)
T.theta = min(max(T.theta, cfg.theta.lb), cfg.theta.ub);
end

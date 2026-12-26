% STAGE 4: final optima + full cross-evaluation matrix.
%   personal optimum  theta*_i = best converged evaluation of participant i
%                     (design, thesis optima, personal BO, group BO evals)
%   group optimum     theta*_G = best group objective among controllers that
%                     were evaluated on all participants
%   cross-evaluation  every theta*_j and theta*_G on every participant
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R));
clear ctxs
cfg = BiExoPaper.config();
cfg.participants = cfg.participants(BiExoPaper.available(cfg));
P = cfg.participants; nP = numel(P);
for k = 1:nP, ctxs(k) = BiExoPaper.loadContext(cfg, P(k)); end %#ok<SAGROW>
c2 = [ctxs.costSim2];

T2 = BiExoPaper.collectJobs(fullfile(cfg.paths.results,'jobs','stage2'));
T3 = BiExoPaper.collectJobs(fullfile(cfg.paths.results,'jobs','stage3'));
A = [T2; T3]; A = A(A.trackCond == "unpowered", :);
save(fullfile(cfg.paths.results,'all_unpowered_evals.mat'), 'A');

% personal optima
thetaP = nan(nP,numel(cfg.theta.lb)); costP = nan(nP,1); srcP = strings(nP,1);
for i = 1:nP
    Ai = A(A.participant == string(P(i).id) & A.converged == 1, :);
    [costP(i), b] = min(Ai.metCost); thetaP(i,:) = Ai.theta(b,:); srcP(i) = Ai.jobId(b);
end

% group optimum: controllers evaluated on all participants (shared keys)
key = A.jobId;
for i = 1:nP, key = replace(key, string(P(i).id) + "_", ""); key = replace(key, "_" + string(P(i).id), ""); end
A.key = key;
uk = unique(A.key);
if strcmp(cfg.theta.param, 'timing'), uk = uk(uk ~= "default"); end   % v3: default theta is participant-specific
G = table(); 
for k = 1:numel(uk)
    rk = A(A.key == uk(k), :);
    if height(rk) ~= nP || any(rk.converged ~= 1), continue; end
    [~, ord] = ismember(string({P.id}), rk.participant);
    if any(ord == 0), continue; end
    g = mean(rk.metCost(ord)' ./ c2);
    G = [G; table(uk(k), rk.theta(1,:), g, 'VariableNames', {'key','theta','g'})]; %#ok<AGROW>
end
[gBest, b] = min(G.g); thetaG = G.theta(b,:);
fprintf('Group optimum %s  g = %.4f  theta = [%s]\n', G.key(b), gBest, num2str(thetaG, '%.3f '));
save(fullfile(cfg.paths.results,'optima.mat'), 'thetaP', 'costP', 'srcP', 'thetaG', 'gBest', 'G');

% cross-evaluation jobs (re-solved fresh so that every entry comes from the same final code)
jobId = strings(0,1); pIdx = zeros(0,1); theta = zeros(0,numel(cfg.theta.lb)); trackCond = strings(0,1); tag = strings(0,1); sv = false(0,1);
for i = 1:nP
    for j = 1:nP
        if cfg.reduced && j ~= i, continue; end   % reduced: own personal optimum only
        jobId(end+1,1) = sprintf('cross_opt%s_on_%s', P(j).id, P(i).id); pIdx(end+1,1) = i; theta(end+1,:) = thetaP(j,:); %#ok<SAGROW>
        trackCond(end+1,1) = "unpowered"; tag(end+1,1) = "crossPersonal"; sv(end+1,1) = (i == j);
    end
    jobId(end+1,1) = sprintf('cross_group_on_%s', P(i).id); pIdx(end+1,1) = i; theta(end+1,:) = thetaG;
    trackCond(end+1,1) = "unpowered"; tag(end+1,1) = "crossGroup"; sv(end+1,1) = true;
    % new personal optimum tracking the measured optimised trial is NOT meaningful (that trial used the
    % thesis controller), so only the thesis-deployed controller is used for H2 (stage 2).
end
jobs = table(jobId, pIdx, theta, trackCond, tag, sv, 'VariableNames', {'jobId','pIdx','theta','trackCond','tag','save'});
BiExoPaper.startPool(cfg);
BiExoPaper.runJobs(cfg, ctxs, jobs, fullfile(cfg.paths.results,'jobs','stage4'));
T4 = BiExoPaper.collectJobs(fullfile(cfg.paths.results,'jobs','stage4'));
save(fullfile(cfg.paths.results,'stage4_results.mat'), 'T4');
writetable(splitvars(T4), fullfile(cfg.paths.results,'stage4_results.csv'));
disp('STAGE4 DONE')

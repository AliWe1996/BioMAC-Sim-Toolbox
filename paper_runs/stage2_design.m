% STAGE 2: shared design on all participants (prediction = tracking the unpowered trial)
%   - 128 scrambled Sobol points in the 4-D controller space
%   - the default controller
%   - all 28 thesis seed optima (gives the cross-evaluation of thesis controllers)
%   + H2: thesis-deployed controller tracking the measured optimised trial (Sim4b, corrected)
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R));
clear ctxs
cfg = BiExoPaper.config();
P = cfg.participants;
avail = BiExoPaper.available(cfg);
fprintf('Stage 2: baselines available for %s\n', strjoin({P(avail).id}, ', '));
for k = avail, ctxs(k) = BiExoPaper.loadContext(cfg, P(k)); end %#ok<SAGROW>
for k = setdiff(1:numel(P), avail), ctxs(k) = ctxs(avail(1)); end   % placeholders, never used

% Design
rng(cfg.design.sobolSeed); ss = scramble(sobolset(numel(cfg.theta.lb)), 'MatousekAffineOwen');
U = net(ss, cfg.design.nSobol);
D = cfg.theta.lb + U .* (cfg.theta.ub - cfg.theta.lb);
isTiming = strcmp(cfg.theta.param, 'timing');   % v3: thesis optima live in another parameter space
if isTiming, TO = table(); else, TO = BiExoPaper.thesisOptima(cfg); end
save(fullfile(cfg.paths.results,'design.mat'), 'D', 'TO');

jobId = strings(0,1); pIdx = zeros(0,1); theta = zeros(0,numel(cfg.theta.lb)); trackCond = strings(0,1); tag = strings(0,1); sv = false(0,1);
for i = avail
    for d = 1:size(D,1)
        jobId(end+1,1) = sprintf('%s_sobol%03d', P(i).id, d); pIdx(end+1,1) = i; theta(end+1,:) = D(d,:);
        trackCond(end+1,1) = "unpowered"; tag(end+1,1) = "sobol"; sv(end+1,1) = false;
    end
    jobId(end+1,1) = sprintf('%s_default', P(i).id); pIdx(end+1,1) = i; theta(end+1,:) = BiExoPaper.defaultTheta(cfg, ctxs(i));
    trackCond(end+1,1) = "unpowered"; tag(end+1,1) = "default"; sv(end+1,1) = true;
    for t = 1:height(TO)
        jobId(end+1,1) = sprintf('%s_thesis_%s_s%d', P(i).id, TO.owner(t), TO.seed(t)); pIdx(end+1,1) = i; %#ok<SAGROW>
        theta(end+1,:) = TO.theta(t,:); trackCond(end+1,1) = "unpowered"; tag(end+1,1) = "thesis";
        sv(end+1,1) = TO.deployed(t) && TO.owner(t) == string(P(i).id);
    end
    if isTiming, continue; end
    % H2: deployed controller, tracking the measured optimised trial (corrected Sim4b)
    dep = TO.theta(TO.owner == string(P(i).id) & TO.deployed, :);
    jobId(end+1,1) = sprintf('%s_deployed_trackOptimised', P(i).id); pIdx(end+1,1) = i; theta(end+1,:) = dep;
    trackCond(end+1,1) = "optimised"; tag(end+1,1) = "sim4b"; sv(end+1,1) = true;
end
jobs = table(jobId, pIdx, theta, trackCond, tag, sv, 'VariableNames', {'jobId','pIdx','theta','trackCond','tag','save'});
% interleave participants so partial results cover everyone
[~, ord] = sortrows([mod((0:height(jobs)-1)', 159), jobs.pIdx]); jobs = jobs(ord,:);
writetable(jobs(:,{'jobId','pIdx','trackCond','tag','save'}), fullfile(cfg.paths.results,'stage2_jobs.csv'));

BiExoPaper.startPool(cfg);
BiExoPaper.runJobs(cfg, ctxs, jobs, fullfile(cfg.paths.results,'jobs','stage2'));
T = BiExoPaper.collectJobs(fullfile(cfg.paths.results,'jobs','stage2'));
save(fullfile(cfg.paths.results,'stage2_results.mat'), 'T');
writetable(splitvars(T), fullfile(cfg.paths.results,'stage2_results.csv'));
disp('STAGE2 DONE')

% GP-smoothed predicted reduction (% vs unpowered) at key controllers, per participant
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R));
cfg = BiExoPaper.config();
P = cfg.participants; nP = numel(P); ids = string({P.id});
S = load(fullfile(cfg.paths.results,'all_unpowered_evals.mat')); A = S.A;
O = load(fullfile(cfg.paths.results,'optima.mat'));
TO = BiExoPaper.thesisOptima(cfg);
c2 = nan(1,nP); for i = 1:nP, ctx = BiExoPaper.loadContext(cfg, P(i)); c2(i) = ctx.costSim2; end
lb = cfg.theta.lb; ub = cfg.theta.ub;
rng(1); gps = cell(nP,1);
for i = 1:nP
    Ai = A(A.participant == ids(i) & A.converged == 1, :);
    gps{i} = fitrgp(Ai.theta, 100*(c2(i) - Ai.metCost)/c2(i), 'KernelFunction','ardmatern52', 'Standardize', true);
end
rng(3); Ns = 50000; As = lb + rand(Ns,4).*(ub-lb);
F = nan(Ns,nP); for i = 1:nP, F(:,i) = predict(gps{i}, As); end
[~, gS] = max(mean(F,2)); thG = As(gS,:);
rows = table();
for i = 1:nP
    [~, b] = max(F(:,i)); thP = As(b,:);
    dep = TO.theta(TO.owner == ids(i) & TO.deployed, :);
    pts = {'default', cfg.theta.default; 'deployed', dep; 'personalSmoothed', thP; 'groupSmoothed', thG; ...
           'personalObserved', O.thetaP(i,:); 'groupObserved', O.thetaG};
    for k = 1:size(pts,1)
        [m, s] = predict(gps{i}, pts{k,2});
        rows = [rows; table(ids(i), string(pts{k,1}), m, s, pts{k,2}, 'VariableNames', {'participant','controller','gpRed','gpSD','theta'})]; %#ok<AGROW>
    end
end
writetable(splitvars(rows), fullfile(cfg.paths.results,'figdata','gp_key_points.csv'));
disp('GPPOINTS DONE')

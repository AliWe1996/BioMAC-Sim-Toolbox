function S = analyseStability(varargin)
%ANALYSESTABILITY  Did the changes actually deliver seed stability?
%
%   S = StableBilevel.analyseStability()
%   S = StableBilevel.analyseStability('resultsDir', path, 'compare', oldDir)
%
%   Reports the same four quantities that diagnosed the instability in the
%   thesis campaign, so the comparison is like for like:
%
%     1. SIGN STABILITY   - does each parameter keep its sign across seeds?
%                           Thesis: concPlantar 7/7, each skew 1/7.
%     2. PARAMETER SPREAD - within-participant range per parameter, as a
%                           fraction of the search width.
%                           Thesis: skews ~0.75, concavities ~0.20-0.27.
%     3. COST SPREAD      - spread of best cost across seeds.
%                           Thesis: median 1.55% (range 0.74-4.05%).
%     4. BUDGET EQUALITY  - evaluations per run; must now be identical.
%                           Thesis: 89 to 200.
%
%   The headline test is 1 and 2. The changes are working if the optimum
%   location stops depending on the seed. Note that cost spread SHRINKING is
%   not by itself success - it was already small; the problem was that very
%   different parameters gave nearly the same cost.

p = inputParser;
p.addParameter('resultsDir', '');
p.addParameter('compare', '');
p.addParameter('cfg', []);
p.parse(varargin{:});
opt = p.Results;

cfg = opt.cfg;
if isempty(cfg), cfg = StableBilevel.config(); end
resultsDir = opt.resultsDir;
if isempty(resultsDir), resultsDir = cfg.paths.results; end

S = struct('participants', {{}}, 'signStable', [], 'range', [], ...
           'costSpreadPct', [], 'evalCounts', {{}});

pd = dir(fullfile(resultsDir, 'P*'));
pd = pd([pd.isdir]);
if isempty(pd)
    error('StableBilevel:noResults', 'No participant folders in %s', resultsDir);
end

names = {'skewDorsi', 'skewPlantar', 'concDorsi', 'concPlantar'};
width = cfg.bo.bounds(2) - cfg.bo.bounds(1);

fprintf('\n==========================================================\n');
fprintf('SEED STABILITY REPORT\n');
fprintf('results: %s\n', resultsDir);
fprintf('==========================================================\n');

allRange = []; allSign = []; allCost = []; ids = {};

for k = 1:numel(pd)
    dirK = fullfile(resultsDir, pd(k).name);
    logs = dir(fullfile(dirK, 'bo_log_seed*.csv'));
    if numel(logs) < 2, continue; end

    best = nan(numel(logs), 4);
    bestCost = nan(numel(logs), 1);
    nEval = nan(numel(logs), 1);

    for j = 1:numel(logs)
        T = readtable(fullfile(dirK, logs(j).name), 'Delimiter', ';');
        nEval(j) = height(T);
        ok = T(T.converged == 1 & ~isnan(T.metCost) & ...
               T.metCost < cfg.inner.maxPlausibleCost, :);
        if height(ok) == 0, continue; end
        [bestCost(j), i] = min(ok.metCost);
        for m = 1:4, best(j, m) = ok.(names{m})(i); end
    end

    valid = ~isnan(bestCost);
    if sum(valid) < 2, continue; end
    best = best(valid, :); bestCost = bestCost(valid);

    rng_ = (max(best, [], 1) - min(best, [], 1)) / width;
    sgn  = arrayfun(@(m) numel(unique(sign(best(:,m)))) == 1, 1:4);
    cSpread = 100*(max(bestCost) - min(bestCost))/min(bestCost);

    ids{end+1} = pd(k).name; %#ok<AGROW>
    allRange = [allRange; rng_];   %#ok<AGROW>
    allSign  = [allSign;  sgn];    %#ok<AGROW>
    allCost  = [allCost;  cSpread];%#ok<AGROW>
    S.evalCounts{end+1} = nEval';  %#ok<AGROW>

    fprintf('\n%s (%d seeds)\n', pd(k).name, sum(valid));
    fprintf('  best costs      : %s  spread %.2f%%\n', ...
            mat2str(round(bestCost', 4)), cSpread);
    fprintf('  evaluations/run : %s\n', mat2str(nEval'));
    for m = 1:4
        if all(isnan(best(:,m))), continue; end
        isFree = ismember(names{m}, cfg.bo.freeParams);
        fprintf('  %-12s range %.3f  sign-stable %d %s\n', ...
                names{m}, rng_(m), sgn(m), ternary(isFree, '', '(fixed)'));
    end
end

S.participants  = ids;
S.signStable    = allSign;
S.range         = allRange;
S.costSpreadPct = allCost;

%% ── Verdict ─────────────────────────────────────────────────────────────────
fprintf('\n----------------------------------------------------------\n');
fprintf('SUMMARY vs THESIS CAMPAIGN\n');
fprintf('----------------------------------------------------------\n');
n = numel(ids);
thesisSign  = [1 1 4 7];      % out of 7
thesisRange = [0.76 0.62 0.27 0.20];

fprintf('%-12s %14s %14s | %12s %12s\n', ...
        'parameter', 'sign now', 'sign thesis', 'range now', 'range thesis');
for m = 1:4
    fprintf('%-12s %10d /%2d %11d /7 | %12.3f %12.3f\n', ...
            names{m}, sum(allSign(:,m)), n, thesisSign(m), ...
            mean(allRange(:,m)), thesisRange(m));
end

fprintf('\ncost spread across seeds: median %.2f%% (thesis 1.55%%)\n', ...
        median(allCost));

allEq = all(cellfun(@(v) numel(unique(v)) == 1, S.evalCounts));
fprintf('equal budgets across seeds: %d  (thesis: no, 89-200)\n', allEq);

freeIdx = find(ismember(names, cfg.bo.freeParams));
passSign  = all(sum(allSign(:, freeIdx), 1) >= ceil(0.8*n));
passRange = all(mean(allRange(:, freeIdx), 1) < 0.25);

fprintf('\nVERDICT\n');
fprintf('  free parameters sign-stable in >=80%% of participants : %d\n', passSign);
fprintf('  mean free-parameter range < 0.25 of search width     : %d\n', passRange);
fprintf('  equal budgets                                        : %d\n', allEq);
if passSign && passRange && allEq
    fprintf('  => Stability achieved.\n');
else
    fprintf(['  => Not yet stable. If the range is still wide on a FREE\n' ...
             '     parameter, that parameter is a flat direction too and\n' ...
             '     is a candidate for fixing (extend CHANGE 1).\n']);
end

%% ── Optional comparison against the old campaign ────────────────────────────
if ~isempty(opt.compare) && isfolder(opt.compare)
    fprintf('\nRe-running the same report on %s for direct comparison:\n', ...
            opt.compare);
    StableBilevel.analyseStability('resultsDir', opt.compare, 'cfg', cfg);
end
end


function out = ternary(c, a, b)
if c, out = a; else, out = b; end
end

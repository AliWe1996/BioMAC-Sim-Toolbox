%======================================================================
%> @file reproduceLoggedCosts.m
%> @brief Test whether logged BO inner-loop costs are reproducible.
%>
%> @details
%> Two logged evaluations for P4 seed 7 did not reproduce when re-solved:
%>
%>     deployed x : logged 2.9793 -> re-solved 3.1144  (+0.1351 W/kg)
%>     median   x : logged 3.0192 -> re-solved 3.1388  (+0.1196 W/kg)
%>
%> P4's entire seed-to-seed spread is 0.0458 W/kg, so these gaps are ~3x
%> larger than the differences the outer loop was selecting between. The
%> baseline chain, the start/end angles and the initial guess were all
%> verified identical, so the inputs are not the cause.
%>
%> The leading hypothesis is that the logged costs depend on WHERE in a
%> long sequential run they were evaluated - accumulated gait2dc MEX
%> global state - rather than only on x. This script tests that directly
%> by re-solving the same parameter sets three ways:
%>
%>   PASS A  'chain_fwd'  : all N solved in sequence in one session
%>                          (mimics the BO loop)
%>   PASS B  'chain_rev'  : the same N in reverse order, same session
%>   PASS C  'cold'       : each solved after clearing the MEX state
%>
%> WHAT THE OUTCOMES MEAN
%>   All three agree with the log            -> the two probes were flukes.
%>   All three agree with each other but not
%>     with the log                          -> a reproducible baseline
%>                                              difference; correctable by
%>                                              re-deriving the costs.
%>   A, B and C disagree with each other     -> order/state dependence. The
%>                                              logged costs are conditioned
%>                                              on evaluation order and the
%>                                              BO was partly selecting on
%>                                              that rather than on x.
%>
%> The decisive number is not the mean offset - it is whether the RANKING
%> of the parameter sets survives. The outer loop only ever used the
%> ordering, so if the ranking is preserved the optimisation is still
%> meaningful even if the absolute values shift.
%>
%> INPUTS (no baselines are re-solved)
%>   results_final/ParN/sim2_unpowered_walking.mat        - for start/end angles
%>   results_final/ParN/sim3_powered_default_walking.mat  - initial guess
%>   results_final/ParN/bilevel_log_BO_seed*.csv          - the logged costs
%>   data/ExoBilevel/<participant tracking files>
%>
%> USAGE
%>   Run from the MATLAB console, NOT through an MCP bridge - the solves
%>   take 25-70 s each and will exceed the bridge timeout.
%>
%>       cd .../mt_exo_bilevel-main
%>       run ExampleScripts/+BIOROB2024/reproduceLoggedCosts.m
%>
%>   Defaults: 1 participant, 8 parameter sets, 3 passes = 24 solves,
%>   roughly 15-25 min. Resumable - completed rows are skipped on restart.
%>
%> NOTE ON evalc: do not wrap the solve in evalc. IPOPT's exit status is
%> parsed from a diary capture, and evalc intercepts the output, which
%> makes every solve look like 'unknown_exit' with nIter = -1.
%======================================================================

clear all %#ok<CLALL>
close all
clc

%% ── Configuration ────────────────────────────────────────────────────────────

path2repo = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(genpath(path2repo));

dataFolder = 'data/ExoBilevel';
modelFile  = 'gait2dc_par.xls';

PARTICIPANTS = {'P4'};      % start with P4 (the two known probes); then {'P7'}
NPOINTS      = 8;           % parameter sets per participant, spread by cost
PASSES       = {'chain_fwd', 'chain_rev', 'cold'};

exoMass_shank = 0.7;
exoMass_foot  = 0.7;

outFolder = fullfile(path2repo, 'results_repro_test');
if ~exist(outFolder, 'dir'), mkdir(outFolder); end

% Tracking filenames differ per participant - these are verified to exist.
cfg = struct();
cfg.P1 = struct('u','par1WithExoBLWalking.mat','seed',42);
cfg.P2 = struct('u','par2BLWithExoWalking.mat','seed',99);
cfg.P3 = struct('u','par3_ExoBaseline.mat','seed',7);
cfg.P4 = struct('u','par4_ExoBaseline.mat','seed',7);
cfg.P5 = struct('u','par5WithExoWalkingBaseline.mat','seed',99);
cfg.P6 = struct('u','par6_ExoBaseline.mat','seed',7);
cfg.P7 = struct('u','par7_ExoBaseline.mat','seed',42);

%% ── Main ─────────────────────────────────────────────────────────────────────

for iP = 1:numel(PARTICIPANTS)
    pid = PARTICIPANTS{iP};
    c   = cfg.(pid);
    parDir = fullfile(path2repo, 'results_final', strrep(pid,'P','Par'));
    outCsv = fullfile(outFolder, sprintf('repro_%s_seed%d.csv', pid, c.seed));

    fprintf('\n================ %s (seed %d) ================\n', pid, c.seed);

    % ── Inputs ───────────────────────────────────────────────────────────
    f_sim2 = fullfile(parDir, 'sim2_unpowered_walking.mat');
    f_sim3 = fullfile(parDir, 'sim3_powered_default_walking');   % no extension
    f_log  = fullfile(parDir, sprintf('bilevel_log_BO_seed%d.csv', c.seed));
    for f = {f_sim2, [f_sim3 '.mat'], f_log}
        if ~exist(f{1}, 'file')
            error('Missing required input: %s', f{1});
        end
    end

    S = load(f_sim2);  resultSim2 = S.result;

    tdPath = fullfile(path2repo, dataFolder, c.u);
    td = TrackingData.loadStruct(tdPath);
    bw = td.participantMass;  bh = td.participantHeight;
    tDur = td.variables.mean{strcmp(td.variables.name, 'dur')};
    tSpd = td.extractData('speed','speed').variables.mean{1};
    fprintf('mass %.2f kg, height %.2f m, dur %.3f s, speed %.3f m/s\n', ...
            bw, bh, tDur, tSpd);

    % Start/end angles come from Sim 2 and define the torque curve. Computed
    % ONCE and reused, so every pass sees an identical controller geometry.
    [sa, ea] = BIOROB2024.findStartEndAngles(resultSim2.problem, resultSim2.X);

    % ── Choose parameter sets spread across the logged cost range ────────
    T = readtable(f_log, 'Delimiter', ';');
    T = T(T.converged == 1 & T.metCost < 6, :);
    T = sortrows(T, 'metCost');
    idx = unique(round(linspace(1, height(T), NPOINTS)));
    P = T(idx, :);
    fprintf('%d converged rows in log; testing %d spread over %.4f-%.4f W/kg\n', ...
            height(T), height(P), P.metCost(1), P.metCost(end));

    XS = [P.skewDorsi, P.skewPlantar, P.concDorsi, P.concPlantar];
    LOGGED = P.metCost;
    TAGS = arrayfun(@(k) sprintf('x%02d', k), 1:height(P), 'UniformOutput', false);

    % ── Resume ───────────────────────────────────────────────────────────
    done = {};
    if exist(outCsv, 'file')
        D = readtable(outCsv, 'Delimiter', ';');
        done = strcat(D.pass, '|', D.xTag);
        fprintf('Resuming: %d rows already present.\n', numel(done));
    end

    % ── Passes ───────────────────────────────────────────────────────────
    for iPass = 1:numel(PASSES)
        pass = PASSES{iPass};
        switch pass
            case 'chain_fwd', order = 1:size(XS,1);
            case 'chain_rev', order = size(XS,1):-1:1;
            case 'cold',      order = 1:size(XS,1);
        end

        fprintf('\n---------- PASS: %s ----------\n', pass);

        % Chain passes start from a clean state so the accumulation, if any,
        % begins at a known point.
        resetMexState();

        for k = order
            tag = TAGS{k};
            if any(strcmp(done, [pass '|' tag]))
                fprintf('  [%s %s] already done, skipping\n', pass, tag);
                continue
            end

            % The cold pass clears the MEX state before EVERY solve; the
            % chain passes deliberately do not.
            if strcmp(pass, 'cold'), resetMexState(); end

            t0 = tic;
            [mc, conv, nIter, mode] = solveAt(XS(k,:), sa, ea, bw, bh, ...
                modelFile, tdPath, tSpd, tDur, f_sim3, ...
                exoMass_shank, exoMass_foot, outFolder);
            el = toc(t0);

            fprintf(['  [%s %s] logged %.4f  ->  %.4f   (%+.4f)  ' ...
                     'conv=%d nIter=%d %s  %.0fs\n'], ...
                    pass, tag, LOGGED(k), mc, mc-LOGGED(k), conv, nIter, mode, el);

            appendRow(outCsv, pass, tag, k, XS(k,:), LOGGED(k), mc, ...
                      conv, nIter, mode, el);
        end
    end

    analyse(outCsv, pid, c.seed);
end

fprintf('\nDone. Results in %s\n', outFolder);


%% ══════════════════════════════════════════════════════════════════════════════
%% Helpers
%% ══════════════════════════════════════════════════════════════════════════════

function resetMexState()
% Unload the gait2dc MEX so the next model construction reinitialises it.
% This is the manipulation the whole test turns on: if costs depend on
% accumulated MEX state, cold and chain passes will disagree.
    try
        clear mex %#ok<CLMEX>
    catch ME
        warning('resetMexState:failed', 'clear mex failed: %s', ME.message);
    end
end


function [metCost, converged, nIter, failMode] = solveAt(x, sa, ea, bw, bh, ...
        modelFile, tdPath, tSpd, tDur, initialGuessFile, ...
        exoM_shank, exoM_foot, outFolder)
% One inner solve at x, replicating bilevelInnerSolve exactly but WITHOUT
% wrapping anything in evalc, so the diary-based exit parser still works.

    trackingData = TrackingData.loadStruct(tdPath);   % fresh: it gets mutated

    model_exo = Gait2dc_HumoAnkle(sa, ea, 0.5, 0.75*bw, ...
                                  [x(1) x(2)], [x(3) x(4)], ...
                                  modelFile, bh, bw);
    gait2dc('Set','Extra Mass',[2, exoM_shank, 0, 0]);
    gait2dc('Set','Extra Mass',[3, exoM_foot,  0, 0]);

    expectedMass = bw + 2*exoM_shank + 2*exoM_foot;
    actualMass   = gait2dc('Get','Total Mass');
    if abs(actualMass - expectedMass) > 0.01
        error('reproduceLoggedCosts:MassMismatch', ...
              'Expected %.2f kg, got %.2f kg', expectedMass, actualMass);
    end

    problemExo = BIOROB2024.walking2D_fixedsteprate( ...
        model_exo, 1, fullfile(outFolder,'inner'), trackingData, ...
        tSpd, tDur, 1, initialGuessFile, 1);

    solver = IPOPT();
    solver.setOptionField('max_iter', 2000);

    % ── Diary capture (must not be nested inside evalc) ──────────────────
    diaryFile = [tempname '.iplog'];
    prevDiaryFile  = get(0,'DiaryFile');
    prevDiaryState = strcmp(get(0,'Diary'), 'on');
    if prevDiaryState, diary off; end

    metCost = 1e6; converged = 0; failMode = 'unset';
    result = []; hadException = false;

    diary(diaryFile); diary on;
    try
        result = solver.solve(problemExo);
    catch ME
        diary off;
        fprintf('    MATLAB exception: %s\n', ME.message);
        hadException = true; failMode = 'matlab_exception';
    end
    diary off;
    if prevDiaryState, diary(prevDiaryFile); diary on; end

    out = '';
    if exist(diaryFile,'file')
        fid = fopen(diaryFile,'r');
        if fid > 0, out = fread(fid,'*char')'; fclose(fid); end
        try; delete(diaryFile); catch; end
    end

    tok = regexp(out, 'Number of Iterations\.+:\s*(\d+)', 'tokens');
    if ~isempty(tok), nIter = str2double(tok{1}{1}); else, nIter = -1; end

    if ~hadException
        if contains(out,'Maximum Number of Iterations Exceeded')
            failMode = 'max_iter';
        elseif contains(out,'Restoration Failed')
            failMode = 'restoration_failed';
        elseif contains(out,'Infeasible Problem Detected') || ...
               contains(out,'Converged to a point of local infeasibility')
            failMode = 'infeasible';
        elseif contains(out,'Optimal Solution Found') || ...
               contains(out,'Solved To Acceptable Level')
            raw = real(result.problem.getMetabolicCost(result.X));
            if isnan(raw) || isinf(raw) || raw <= 0
                failMode = 'invalid_cost';
            else
                metCost = raw; converged = 1;
                if contains(out,'Optimal Solution Found')
                    failMode = 'optimal';
                else
                    failMode = 'acceptable';
                end
            end
        else
            failMode = 'unknown_exit';
        end
    end
end


function appendRow(csv, pass, tag, k, x, logged, mc, conv, nIter, mode, el)
    if ~exist(csv,'file')
        fid = fopen(csv,'w');
        fprintf(fid, ['timestamp;pass;xTag;xIndex;skewDorsi;skewPlantar;' ...
                      'concDorsi;concPlantar;loggedCost;resolvedCost;' ...
                      'diff;converged;nIter;failMode;seconds\n']);
        fclose(fid);
    end
    fid = fopen(csv,'a');
    fprintf(fid, '%s;%s;%s;%d;%.6f;%.6f;%.6f;%.6f;%.6f;%.6f;%.6f;%d;%d;%s;%.1f\n', ...
        char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')), pass, tag, k, ...
        x(1), x(2), x(3), x(4), logged, mc, mc-logged, conv, nIter, mode, el);
    fclose(fid);
end


function analyse(csv, pid, seed)
% Offsets, agreement between passes, and - the number that matters -
% whether the RANKING of the parameter sets is preserved.

    if ~exist(csv,'file'), return; end
    D = readtable(csv, 'Delimiter', ';');
    D = D(D.converged == 1, :);
    if height(D) == 0
        fprintf('\nNo converged rows for %s.\n', pid); return
    end

    fprintf('\n==================================================\n');
    fprintf('REPRODUCIBILITY SUMMARY: %s seed %d\n', pid, seed);
    fprintf('==================================================\n');

    passes = unique(D.pass);

    fprintf('\n1. OFFSET FROM LOGGED COST (W/kg)\n');
    fprintf('%-12s %5s %10s %10s %10s %10s\n','pass','n','mean','sd','min','max');
    for p = passes'
        d = D.diff(strcmp(D.pass, p{1}));
        fprintf('%-12s %5d %10.4f %10.4f %10.4f %10.4f\n', ...
                p{1}, numel(d), mean(d), std(d), min(d), max(d));
    end
    fprintf(['\n   A small sd means a CONSISTENT shift (correctable).\n' ...
             '   A large sd means the gap depends on x (not correctable).\n']);

    % ── Do the passes agree with each other? ─────────────────────────────
    fprintf('\n2. AGREEMENT BETWEEN PASSES (max |difference| per x)\n');
    W = unstack(D(:,{'xTag','pass','resolvedCost'}), 'resolvedCost', 'pass');
    vars = setdiff(W.Properties.VariableNames, {'xTag'});
    if numel(vars) >= 2
        M = W{:, vars};
        ok = all(~isnan(M), 2);
        if any(ok)
            spread = max(M(ok,:),[],2) - min(M(ok,:),[],2);
            fprintf('   n=%d complete, max spread %.6f, mean %.6f, median %.6f\n', ...
                    sum(ok), max(spread), mean(spread), median(spread));
            fprintf(['\n   Spread ~1e-4  -> passes agree; the gap to the log is\n' ...
                     '                    NOT order/state dependence.\n' ...
                     '   Spread ~1e-1  -> order/state dependence confirmed.\n']);
        end
    else
        fprintf('   (need >=2 completed passes)\n');
    end

    % ── The decisive test: is the ranking preserved? ─────────────────────
    fprintf('\n3. RANKING PRESERVATION (this is what the outer loop used)\n');
    for p = passes'
        d = D(strcmp(D.pass, p{1}), :);
        if height(d) < 3, continue; end
        rho = NaN;
        try
            rho = corr(d.loggedCost, d.resolvedCost, 'type','Spearman');
        catch
            % Statistics Toolbox unavailable - rank correlation by hand
            [~,i1] = sort(d.loggedCost);   r1(i1) = 1:height(d); %#ok<AGROW>
            [~,i2] = sort(d.resolvedCost); r2(i2) = 1:height(d); %#ok<AGROW>
            r1 = r1(:); r2 = r2(:);
            rho = 1 - 6*sum((r1-r2).^2)/(height(d)*(height(d)^2-1));
            clear r1 r2
        end
        [~, iLog] = min(d.loggedCost);
        [~, iRes] = min(d.resolvedCost);
        fprintf('   %-12s Spearman rho = %+.3f | argmin preserved: %d (%s -> %s)\n', ...
                p{1}, rho, strcmp(d.xTag{iLog}, d.xTag{iRes}), ...
                d.xTag{iLog}, d.xTag{iRes});
    end
    fprintf(['\n   rho near +1 and argmin preserved -> the optimisation still\n' ...
             '   selected the right parameters; only the absolute costs shift.\n' ...
             '   rho low or argmin changed -> the reported optimum is an\n' ...
             '   artefact and the deployed controllers need re-deriving.\n']);
end

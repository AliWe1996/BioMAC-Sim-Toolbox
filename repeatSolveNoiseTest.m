%======================================================================
%> @file repeatSolveNoiseTest.m
%> @brief Quantify local-optimum multiplicity in the bilevel inner loop.
%>
%> @details
%> The inner loop is DETERMINISTIC in the Bezier parameters x: the initial
%> guess is always resultFile_sim3_walking, so re-solving the same x twice
%> returns the identical metabolic cost. Any apparent "noise" in the
%> objective is therefore not stochastic - it comes from IPOPT converging
%> to different local optima as x moves.
%>
%> This script measures how large that effect is. For a fixed x it re-solves
%> the OCP R times from PERTURBED initial guesses and records the spread of
%> the returned metabolic cost. That spread is the noise floor of the
%> objective: the part of the cost variation that reflects which local
%> optimum IPOPT happened to find, rather than a real dependence on x.
%>
%> Interpretation:
%>   spread << difference between seed optima -> the optimiser found
%>       genuine structure and the seed-to-seed disagreement is real.
%>   spread ~  difference between seed optima -> the optimiser was partly
%>       chasing local-optimum multiplicity and those optima are not
%>       resolvable.
%>
%> Output: one CSV per participant, same schema as bilevel_log_BO_*.csv
%> plus xTag, repeat and sigma columns. Resumable - already-completed rows
%> are skipped, so the script can be stopped and restarted.
%>
%> USAGE
%>   1. Put the participant data in data/ExoBilevel (see README_ExoBilevel).
%>   2. Set PARTICIPANTS and the run-size settings below.
%>   3. Run. Budget roughly 60 s per solve:
%>          nParticipants x nParamSets x nSigmas x nRepeats x 60 s
%>      The defaults below are ~3.5 h. Start with ONE participant.
%======================================================================

clear all %#ok<CLALL>
close all
clc

%% ── Configuration ────────────────────────────────────────────────────────────

path2repo = fileparts(mfilename('fullpath'));
addpath(genpath(path2repo));

dataFolder = 'data/ExoBilevel';
modelFile  = 'gait2dc_par.xls';

% Which participants to test. Start with one.
PARTICIPANTS = {'P4','P7'};     % e.g. {'P3','P4','P7'} or {'P1',...,'P7'}

% Initial-guess perturbation sizes (multiplicative, see perturbGuess below).
% 0 is the control condition: it must reproduce the logged cost exactly.
SIGMAS   = [0, 0.02, 0.10];
NREPEATS = 5;                    % repeats per (x, sigma); sigma=0 forced to 1

% How many parameter sets per participant, drawn from the BO log:
%   'deployed' - the seed's best x that was actually deployed
%   'median'   - a mid-cost converged x
%   'poor'     - a high-cost converged x
XSELECTION = {'deployed'};

exoMass_shank = 0.7;
exoMass_foot  = 0.7;
Wtrack        = 1;
isSymmetric   = 1;

outFolder = fullfile(path2repo, 'results_noise_test');
if ~exist(outFolder, 'dir'), mkdir(outFolder); end

% Per-participant mocap filenames and the deployed seed. Filename
% conventions differ between participants - check data/ExoBilevel and fix
% any that do not match before running.
cfg = struct();
cfg.P1 = struct('n','par1NoExoWalking.mat','u','par1WithExoBLWalking.mat','p','par1WithExoDFWalking.mat','seed',42);
cfg.P2 = struct('n','par2NoExoWalking.mat','u','par2BLWithExoWalking.mat','p','par2DFWithExoWalking.mat','seed',99);
cfg.P3 = struct('n','par3_NoExoWalking.mat','u','par3_ExoBaseline.mat','p','par3_ExoDefault.mat','seed',7);
cfg.P4 = struct('n','par4_NoExoWalking.mat','u','par4_ExoBaseline.mat','p','par4_ExoDefault.mat','seed',7);
cfg.P5 = struct('n','par5NoExoWalking.mat','u','par5WithExoWalkingBaseline.mat','p','par5WithExoWalkingDefaultParameteres.mat','seed',99);
cfg.P6 = struct('n','par6_NoExoWalking.mat','u','par6_ExoBaseline.mat','p','par6_ExoDefault.mat','seed',7);
cfg.P7 = struct('n','par7_NoExoWalking.mat','u','par7_ExoBaseline.mat','p','par7_ExoDefault.mat','seed',42);

%% ── Main loop ────────────────────────────────────────────────────────────────

for iP = 1:numel(PARTICIPANTS)
    pid = PARTICIPANTS{iP};
    fprintf('\n================ %s ================\n', pid);
    c = cfg.(pid);

    resultFolderAbs = fullfile(path2repo, 'results_noise_test', pid);
    if ~exist(resultFolderAbs, 'dir'), mkdir(resultFolderAbs); end
    samplesFolder = fullfile(resultFolderAbs, 'samples');
    if ~exist(samplesFolder, 'dir'), mkdir(samplesFolder); end

    outCsv = fullfile(outFolder, sprintf('noise_test_%s.csv', pid));

    % ── Rebuild Sim 1, Sim 2, Sim 3 (cached after the first run) ──────────
    [resultSim2, resultFile_sim3, tdPathUnpowered, tSpeed, tDur] = ...
        buildBaseline(path2repo, dataFolder, modelFile, c, ...
                      resultFolderAbs, exoMass_shank, exoMass_foot, ...
                      Wtrack, isSymmetric);

    % ── Pick the parameter sets to re-solve ──────────────────────────────
    logCsv = fullfile(path2repo, 'results_final', ...
                      strrep(pid,'P','Par'), ...
                      sprintf('bilevel_log_BO_seed%d.csv', c.seed));
    if ~exist(logCsv, 'file')
        warning('Log not found, skipping %s: %s', pid, logCsv); continue
    end
    [XSETS, XTAGS, XCOSTS] = pickParamSets(logCsv, XSELECTION);

    % ── Resume support ───────────────────────────────────────────────────
    done = {};
    if exist(outCsv, 'file')
        Tdone = readtable(outCsv, 'Delimiter', ';');
        done  = Tdone.sampleTag;
        fprintf('Resuming: %d rows already present.\n', numel(done));
    end

    % ── Sweep ────────────────────────────────────────────────────────────
    for iX = 1:numel(XSETS)
        x = XSETS{iX};
        fprintf('\n--- %s / %s  (logged cost %.4f) ---\n', ...
                pid, XTAGS{iX}, XCOSTS(iX));
        fprintf('    x = [%.4f %.4f %.4f %.4f]\n', x(1), x(2), x(3), x(4));

        for sigma = SIGMAS
            nRep = NREPEATS;
            if sigma == 0, nRep = 1; end   % deterministic control

            for r = 1:nRep
                tag = sprintf('%s_%s_s%03d_r%02d', pid, XTAGS{iX}, ...
                              round(sigma*1000), r);
                if any(strcmp(done, tag))
                    fprintf('  [%s] already done, skipping\n', tag); continue
                end

                rng(1000*iX + round(sigma*1000) + r);   % reproducible jitter

                t0 = tic;
                solveOnce(x, sigma, tag, outCsv, ...
                          resultSim2, modelFile, tdPathUnpowered, ...
                          tSpeed, tDur, isSymmetric, ...
                          resultFile_sim3, ...
                          fullfile(resultFolderAbs,'noise_inner'), ...
                          samplesFolder, exoMass_shank, exoMass_foot);
                fprintf('  [%s] done in %.0f s\n', tag, toc(t0));
            end
        end
    end

    summarise(outCsv, pid);
end

fprintf('\nAll done. CSVs in %s\n', outFolder);


%% ══════════════════════════════════════════════════════════════════════════════
%% Helper functions
%% ══════════════════════════════════════════════════════════════════════════════

function [resultSim2, resultFile_sim3, tdPathUnpowered, tSpeed, tDur] = ...
    buildBaseline(path2repo, dataFolder, modelFile, c, resultFolderAbs, ...
                  exoMass_shank, exoMass_foot, Wtrack, isSymmetric)
% Reproduces Stage 0, Sim 1, Sim 2, Sim 3 from Runmain_BO_P2.m. Results are
% cached on disk, so this is only expensive the first time.

    rf_standing = fullfile(resultFolderAbs, 'sim_standing');
    rf_sim1     = fullfile(resultFolderAbs, 'sim1_no_exo_walking');
    rf_sim2     = fullfile(resultFolderAbs, 'sim2_unpowered_walking');
    rf_sim3     = fullfile(resultFolderAbs, 'sim3_powered_default_walking');

    solver = IPOPT();

    % ── Stage 0: standing ────────────────────────────────────────────────
    td1 = TrackingData.loadStruct(fullfile(path2repo, dataFolder, c.n));
    bw = td1.participantMass;  bh = td1.participantHeight;

    clear model
    model = Gait2dc(modelFile, bh, bw);
    problemStanding = BIOROB2024.standing2D(model, rf_standing);
    if ~exist([rf_standing '.mat'], 'file')
        rS = solver.solve(problemStanding);  rS.save(rf_standing);
    end

    % ── Sim 1: no exo ────────────────────────────────────────────────────
    tDur1   = td1.variables.mean{strcmp(td1.variables.name, 'dur')};
    tSpeed1 = td1.extractData('speed','speed').variables.mean{1};
    problemSim1 = BIOROB2024.walking2D_fixedsteprate( ...
        model, Wtrack, rf_sim1, td1, tSpeed1, tDur1, isSymmetric, ...
        rf_standing, 0);
    if ~exist([rf_sim1 '.mat'], 'file')
        r1 = solver.solve(problemSim1);  r1.save(rf_sim1);
    end

    % ── Sim 2: unpowered exo ─────────────────────────────────────────────
    tdPathUnpowered = fullfile(path2repo, dataFolder, c.u);
    td2 = TrackingData.loadStruct(tdPathUnpowered);
    bw2 = td2.participantMass;  bh2 = td2.participantHeight;

    clear model
    model = Gait2dc(modelFile, bh2, bw2);
    gait2dc('Set','Extra Mass',[2, exoMass_shank, 0, 0]);
    gait2dc('Set','Extra Mass',[3, exoMass_foot,  0, 0]);

    tDur   = td2.variables.mean{strcmp(td2.variables.name, 'dur')};
    tSpeed = td2.extractData('speed','speed').variables.mean{1};

    problemSim2 = BIOROB2024.walking2D_fixedsteprate( ...
        model, Wtrack, rf_sim2, td2, tSpeed, tDur, isSymmetric, rf_sim1, 0);
    if ~exist([rf_sim2 '.mat'], 'file')
        r2 = solver.solve(problemSim2);  r2.save(rf_sim2);
    end
    tmp = load(rf_sim2);  resultSim2 = tmp.result;

    % ── Sim 3: powered, default Bezier - this is the inner-loop guess ────
    td3 = TrackingData.loadStruct(fullfile(path2repo, dataFolder, c.p));
    [sa, ea] = BIOROB2024.findStartEndAngles(resultSim2.problem, resultSim2.X);

    clear model
    model = Gait2dc_HumoAnkle(sa, ea, 0.5, 0.75*bw2, ...
                              [0.0 0.0], [0.4 0.0], modelFile, bh2, bw2);
    gait2dc('Set','Extra Mass',[2, exoMass_shank, 0, 0]);
    gait2dc('Set','Extra Mass',[3, exoMass_foot,  0, 0]);

    problemSim3 = BIOROB2024.walking2D_fixedsteprate( ...
        model, Wtrack, rf_sim3, td3, tSpeed, tDur, isSymmetric, rf_sim2, 1);
    if ~exist([rf_sim3 '.mat'], 'file')
        solver.setOptionField('max_iter', 2000);
        r3 = solver.solve(problemSim3);  r3.save(rf_sim3);
    end

    resultFile_sim3 = rf_sim3;
end


function [XSETS, XTAGS, XCOSTS] = pickParamSets(logCsv, selection)
% Draw parameter sets from a BO log: the best (deployed), a median-cost one
% and a high-cost one. All must be converged.

    T = readtable(logCsv, 'Delimiter', ';');
    T = T(T.converged == 1 & T.metCost < 6, :);      % drop degenerate solves
    T = sortrows(T, 'metCost');

    XSETS = {}; XTAGS = {}; XCOSTS = [];
    for k = 1:numel(selection)
        switch selection{k}
            case 'deployed', idx = 1;
            case 'median',   idx = round(height(T)/2);
            case 'poor',     idx = max(1, height(T) - 5);
            otherwise, error('Unknown selection: %s', selection{k});
        end
        XSETS{end+1}  = [T.skewDorsi(idx), T.skewPlantar(idx), ...
                         T.concDorsi(idx), T.concPlantar(idx)]; %#ok<AGROW>
        XTAGS{end+1}  = selection{k};                            %#ok<AGROW>
        XCOSTS(end+1) = T.metCost(idx);                          %#ok<AGROW>
    end
end


function Xp = perturbGuess(X0, sigma)
% Multiplicative jitter, in the spirit of the toolbox's 'random_smart'
% option but much milder and centred on 1 so the guess stays feasible.
% sigma = 0 returns X0 unchanged (deterministic control condition).
    if sigma == 0, Xp = X0; return; end
    Xp = X0 .* (1 + sigma*randn(size(X0)));
end


function solveOnce(x, sigma, tag, outCsv, resultSim2, modelFile, ...
                   tdPath, tSpeed, tDur, isSymmetric, resultFile_sim3, ...
                   resultFileInner, samplesFolder, exoM_shank, exoM_foot)
% One inner solve with a perturbed initial guess. Mirrors
% bilevelInnerSolve.m but overrides the initial guess and logs sigma.

    trackingData = TrackingData.loadStruct(tdPath);
    bw = trackingData.participantMass;
    bh = trackingData.participantHeight;

    [sa, ea] = BIOROB2024.findStartEndAngles(resultSim2.problem, resultSim2.X);

    model_exo = Gait2dc_HumoAnkle(sa, ea, 0.5, 0.75*bw, ...
                                  [x(1) x(2)], [x(3) x(4)], ...
                                  modelFile, bh, bw);
    gait2dc('Set','Extra Mass',[2, exoM_shank, 0, 0]);
    gait2dc('Set','Extra Mass',[3, exoM_foot,  0, 0]);

    expectedMass = bw + 2*exoM_shank + 2*exoM_foot;
    if abs(gait2dc('Get','Total Mass') - expectedMass) > 0.01
        error('repeatSolveNoiseTest:MassMismatch', ...
              'Extra mass not applied for %s', tag);
    end

    problemExo = BIOROB2024.walking2D_fixedsteprate( ...
        model_exo, 1, resultFileInner, trackingData, ...
        tSpeed, tDur, isSymmetric, resultFile_sim3, 1);

    % ── Override the initial guess ───────────────────────────────────────
    % walking2D_fixedsteprate has already loaded the Sim 3 guess, so take it
    % from the problem. Fall back to the Sim 3 result file if the property
    % is not readable in this toolbox version.
    try
        X0 = problemExo.initialguess.X;
    catch
        tmp = load(resultFile_sim3);  X0 = tmp.result.X;
    end
    if isempty(X0)
        tmp = load(resultFile_sim3);  X0 = tmp.result.X;
    end

    % CRITICAL: the string form of makeinitialguess also stores
    % initialguess.info = result.info, which carries the IPOPT warm-start
    % multipliers (zl, zu, lambda). Passing a numeric X overwrites info and
    % silently COLD-starts the solve. That alone shifts the converged cost
    % by ~4.5%, far more than the effect being measured here, so the
    % warm-start info must be captured and restored.
    info0 = [];
    try, info0 = problemExo.initialguess.info; catch, end
    problemExo.makeinitialguess(perturbGuess(X0, sigma));
    if ~isempty(info0)
        try
            problemExo.initialguess.info = info0;
        catch
            warning('Could not restore warm-start info - solve is cold-started.');
        end
    end

    % ── Solve with diary capture ─────────────────────────────────────────
    solver = IPOPT();
    solver.setOptionField('max_iter', 2000);

    diaryFile = [tempname '.iplog'];
    prevDiaryFile  = get(0,'DiaryFile');
    prevDiaryState = strcmp(get(0,'Diary'), 'on');
    if prevDiaryState, diary off; end

    metCost = 1e6; converged = 0; failMode = 'unset';
    result = []; matlabException = false;

    diary(diaryFile); diary on;
    try
        result = solver.solve(problemExo);
    catch ME
        diary off;
        fprintf('  [%s] MATLAB exception: %s\n', tag, ME.message);
        matlabException = true; failMode = 'matlab_exception';
    end
    diary off;
    if prevDiaryState, diary(prevDiaryFile); diary on; end

    solverOutput = '';
    if exist(diaryFile,'file')
        fid = fopen(diaryFile,'r');
        if fid > 0, solverOutput = fread(fid,'*char')'; fclose(fid); end
        try; delete(diaryFile); catch; end
    end

    iterMatch = regexp(solverOutput, 'Number of Iterations\.+:\s*(\d+)', 'tokens');
    if ~isempty(iterMatch), nIter = str2double(iterMatch{1}{1}); else, nIter = -1; end

    if ~matlabException
        if contains(solverOutput,'error when executing the Jacobian callback') || ...
           contains(solverOutput,'IpoptException') || ...
           contains(solverOutput,'Error using Ipopt Matlab interface')
            failMode = 'ipopt_callback_error';
        elseif contains(solverOutput,'Maximum Number of Iterations Exceeded')
            failMode = 'max_iter';
        elseif contains(solverOutput,'Infeasible Problem Detected') || ...
               contains(solverOutput,'Converged to a point of local infeasibility')
            failMode = 'infeasible';
        elseif contains(solverOutput,'Restoration Failed')
            failMode = 'restoration_failed';
        elseif contains(solverOutput,'Optimal Solution Found') || ...
               contains(solverOutput,'Solved To Acceptable Level')
            try
                rawCost = real(result.problem.getMetabolicCost(result.X));
                if isnan(rawCost) || isinf(rawCost) || rawCost <= 0
                    failMode = 'invalid_cost';
                else
                    metCost = rawCost; converged = 1;
                    if contains(solverOutput,'Optimal Solution Found')
                        failMode = 'optimal';
                    else
                        failMode = 'acceptable';
                    end
                end
            catch costME
                fprintf('  [%s] cost eval threw: %s\n', tag, costME.message);
                failMode = 'cost_eval_error';
            end
        else
            failMode = 'unknown_exit';
        end

        if ~isempty(result)
            try; result.save(fullfile(samplesFolder, ['sample_' tag])); catch; end
        end
    end

    fprintf('  [%s] sigma=%.3f  metCost=%.4f  conv=%d  nIter=%d  %s\n', ...
            tag, sigma, metCost, converged, nIter, failMode);

    appendRow(outCsv, tag, x, sigma, metCost, converged, nIter, failMode);
end


function appendRow(outCsv, tag, x, sigma, metCost, converged, nIter, failMode)
    if ~exist(outCsv, 'file')
        fid = fopen(outCsv, 'w');
        fprintf(fid, ['timestamp;sampleTag;sigma;skewDorsi;skewPlantar;', ...
                      'concDorsi;concPlantar;metCost;converged;nIter;failMode\n']);
        fclose(fid);
    end
    fid = fopen(outCsv, 'a');
    fprintf(fid, '%s;%s;%.4f;%.6f;%.6f;%.6f;%.6f;%.6f;%d;%d;%s\n', ...
            char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')), ...
            tag, sigma, x(1), x(2), x(3), x(4), metCost, converged, ...
            nIter, failMode);
    fclose(fid);
end


function summarise(outCsv, pid)
% Print the noise floor per (parameter set, sigma).
    if ~exist(outCsv,'file'), return; end
    T = readtable(outCsv, 'Delimiter', ';');
    T = T(T.converged == 1, :);
    if height(T) == 0, fprintf('\nNo converged rows for %s.\n', pid); return; end

    fprintf('\n===== NOISE FLOOR SUMMARY: %s =====\n', pid);
    fprintf('%-12s %8s %6s %10s %10s %10s\n', ...
            'paramSet','sigma','n','mean','sd','range');

    tags = regexp(T.sampleTag, '^P\d+_([a-z]+)_', 'tokens');
    setName = cellfun(@(c) c{1}{1}, tags, 'UniformOutput', false);

    for s = unique(setName)'
        for sg = unique(T.sigma)'
            m = strcmp(setName, s{1}) & T.sigma == sg;
            if ~any(m), continue; end
            v = T.metCost(m);
            fprintf('%-12s %8.3f %6d %10.4f %10.4f %10.4f\n', ...
                    s{1}, sg, numel(v), mean(v), std(v), max(v)-min(v));
        end
    end
    fprintf(['\nCompare the sd against the seed-to-seed spread of the ' ...
             'optimum for this\nparticipant (from the thesis, ~0.02-0.15 ' ...
             'W/kg). If they are comparable,\nthe seed optima are not ' ...
             'resolvable.\n']);
end

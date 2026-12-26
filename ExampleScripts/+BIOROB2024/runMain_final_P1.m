%======================================================================
%> @file runMain_final_P1.m
%> @brief Forward simulation of the optimised exoskeleton controller for P1.
%>
%> The bilevel optimisation is not run here. Its converged result is
%> imported and compared against a simulation that tracks the measured
%> optimised-condition kinematics.
%>
%>   Stage 0:  Standing
%>   Sim 1:    Walking without exoskeleton
%>   Sim 2:    Walking with unpowered exoskeleton
%>   Sim 3:    Powered exoskeleton, default Bezier parameters
%>   Sim 4a:   Powered exoskeleton, optimised Bezier parameters, unpowered
%>             condition tracking. Imported from the bilevel result file and
%>             not re-solved, so its metabolic cost is identical to the
%>             bilevel value.
%>   Sim 4b:   Powered exoskeleton, optimised Bezier parameters, measured
%>             optimised condition tracking.
%>
%> Sim 4a tracks the unpowered condition because the bilevel optimisation was
%> run before optimised condition mocap was available.
%======================================================================

clear all
close all
clc

%% ── Configuration ────────────────────────────────────────────────────────────

path2repo = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(genpath(path2repo));

dataFolder   = 'data/ExoBilevel';
modelFile    = 'gait2dc_par.xls';
resultFolder = 'results/ExoBilevel/Par1_2_1';


% Mocap files
mocapFile_noExo     = 'par1NoExoWalking.mat';
mocapFile_unpowered = 'par1WithExoBLWalking.mat';
mocapFile_powered   = 'par1WithExoDFWalking.mat';
mocapFile_optimized = 'par1_ExoOptimized.mat';


% Exoskeleton mass (1.4 kg/leg total, split shank/foot)
exoMass_shank = 0.7;
exoMass_foot  = 0.7;

% Objective weights for Sim 1-3 and the bilevel inner solve
Wtrack      = 1.0;
isSymmetric = 1;


Wtrack_sim4b  = 1.0;  
Weffort_sim4b = [];  

% Controller parameters
defaultSkew      = [0.0, 0.0];
defaultConcavity = [0.4, 0.0];

optSkew      = [-0.5609, -0.0279];   % [skewDorsi, skewPlantar]
optConcavity = [0.9984,  0.7686];   % [concDorsi, concPlantar]

minActuatedTorque = 0.5; 
maxIter_standard  = 2000;    

% Converged result for the selected BO seed, written at the end of the
% bilevel run. Sim 4a imports this instead of re-solving.

bilevelResultFile = fullfile(path2repo, 'results/ExoBilevel/Par1_2', ...
    'sim4_powered_optimal_walking_BO.mat');



% Build absolute paths
resultFolderAbs = fullfile(path2repo, resultFolder);
if ~exist(resultFolderAbs, 'dir'), mkdir(resultFolderAbs); end

resultFile_standing     = fullfile(resultFolderAbs, 'sim_standing');
resultFile_sim1_walking = fullfile(resultFolderAbs, 'sim1_no_exo_walking');
resultFile_sim2_walking = fullfile(resultFolderAbs, 'sim2_unpowered_walking');
resultFile_sim3_walking = fullfile(resultFolderAbs, 'sim3_powered_default_walking');
resultFile_sim4a        = fullfile(resultFolderAbs, 'sim4a_optimized_bilevel');

% Sim 4b was run at Wtrack = 1.0; the weight is kept in the filename.
resultFile_sim4b = fullfile(resultFolderAbs, 'sim4b_optimized_experimental_Wt1p00');
weightTag = 'Wt1p00';

%% ══════════════════════════════════════════════════════════════════════════════
%% STAGE 0: STANDING
%% ══════════════════════════════════════════════════════════════════════════════
fprintf('\n========== STAGE 0: Standing ==========\n');

trackingData_noExo = TrackingData.loadStruct(fullfile(path2repo, dataFolder, mocapFile_noExo));
bodyweight_noExo = trackingData_noExo.participantMass;
bodyheight_noExo = trackingData_noExo.participantHeight;

clear model
model = Gait2dc(modelFile, bodyheight_noExo, bodyweight_noExo);

fprintf('Standing total mass: %.2f kg (expected %.2f)\n', ...
    gait2dc('Get', 'Total Mass'), bodyweight_noExo);

problemStanding = BIOROB2024.standing2D(model, resultFile_standing);
solver = IPOPT();

if ~exist([resultFile_standing '.mat'], 'file')
    resultStanding = solver.solve(problemStanding);
    resultStanding.save(resultFile_standing);
else
    fprintf('Standing solution already exists - loading.\n');
    tmp = load(resultFile_standing);
    resultStanding = tmp.result;
end

figure();
resultStanding.problem.model.showStick( ...
    resultStanding.X(resultStanding.problem.idx.states));
title('Stage 0: Standing');

%% ══════════════════════════════════════════════════════════════════════════════
%% SIM 1: WALKING WITHOUT EXOSKELETON
%% ══════════════════════════════════════════════════════════════════════════════
fprintf('\n========== SIM 1: No-exo walking ==========\n');

targetDuration_sim1 = trackingData_noExo.variables.mean{ ...
    strcmp(trackingData_noExo.variables.name, 'dur')};
targetSpeed_sim1 = trackingData_noExo.extractData('speed', 'speed').variables.mean{1};

problemSim1 = BIOROB2024.walking2D_fixedsteprate( ...
    model, Wtrack, resultFile_sim1_walking, trackingData_noExo, ...
    targetSpeed_sim1, targetDuration_sim1, isSymmetric, resultFile_standing, 0);

if ~exist([resultFile_sim1_walking '.mat'], 'file')
    resultSim1 = solver.solve(problemSim1);
    resultSim1.save(resultFile_sim1_walking);
else
    fprintf('Sim 1 walking solution already exists - loading.\n');
    tmp = load(resultFile_sim1_walking);
    resultSim1 = tmp.result;
end

figure();
resultSim1.problem.model.showStick( ...
    resultSim1.X(resultSim1.problem.idx.states), [], 0, 0, 0, 0);
title('Sim 1: Walking without exoskeleton');

metCost_sim1 = resultSim1.problem.getMetabolicCost(resultSim1.X);
fprintf('Sim 1 metabolic cost: %.4f\n', metCost_sim1);

%% ══════════════════════════════════════════════════════════════════════════════
%% SIM 2: UNPOWERED-EXO WALKING
%% ══════════════════════════════════════════════════════════════════════════════
fprintf('\n========== SIM 2: Unpowered-exo walking ==========\n');

trackingData_unpowered = TrackingData.loadStruct(fullfile(path2repo, dataFolder, mocapFile_unpowered));
bodyweight_unpowered = trackingData_unpowered.participantMass;
bodyheight_unpowered = trackingData_unpowered.participantHeight;

clear model
model = Gait2dc(modelFile, bodyheight_unpowered, bodyweight_unpowered);
gait2dc('Set', 'Extra Mass', [2, exoMass_shank, 0, 0]);
gait2dc('Set', 'Extra Mass', [3, exoMass_foot,  0, 0]);

expectedMass_sim2 = bodyweight_unpowered + 2*exoMass_shank + 2*exoMass_foot;
fprintf('Sim 2 total mass: %.2f kg (expected %.2f)\n', ...
    gait2dc('Get', 'Total Mass'), expectedMass_sim2);

targetDuration_sim2 = trackingData_unpowered.variables.mean{ ...
    strcmp(trackingData_unpowered.variables.name, 'dur')};
targetSpeed_sim2 = trackingData_unpowered.extractData('speed', 'speed').variables.mean{1};

problemSim2 = BIOROB2024.walking2D_fixedsteprate( ...
    model, Wtrack, resultFile_sim2_walking, trackingData_unpowered, ...
    targetSpeed_sim2, targetDuration_sim2, isSymmetric, resultFile_sim1_walking, 0);

if ~exist([resultFile_sim2_walking '.mat'], 'file')
    resultSim2 = solver.solve(problemSim2);
    resultSim2.save(resultFile_sim2_walking);
else
    fprintf('Sim 2 walking solution already exists - loading.\n');
    tmp = load(resultFile_sim2_walking);
    resultSim2 = tmp.result;
end

figure();
resultSim2.problem.model.showStick( ...
    resultSim2.X(resultSim2.problem.idx.states), [], 0, 0, 0, 0);
title('Sim 2: Walking with unpowered exoskeleton (+1.4 kg/leg)');

metCost_sim2 = resultSim2.problem.getMetabolicCost(resultSim2.X);
fprintf('Sim 2 metabolic cost: %.4f\n', metCost_sim2);

% Bezier anchor angles - taken from Sim 2, identical to the bilevel inner solve
[startAngle, endAngle] = BIOROB2024.findStartEndAngles(resultSim2.problem, resultSim2.X);

%% ══════════════════════════════════════════════════════════════════════════════
%% SIM 3: POWERED-EXO WALKING, DEFAULT Bezier parameters
%% ══════════════════════════════════════════════════════════════════════════════
fprintf('\n========== SIM 3: Powered-exo walking (default Bezier) ==========\n');

trackingData_powered = TrackingData.loadStruct(fullfile(path2repo, dataFolder, mocapFile_powered));

clear model
model = buildExoModel(startAngle, endAngle, minActuatedTorque, ...
    0.75 * bodyweight_unpowered, defaultSkew, defaultConcavity, modelFile, ...
    bodyheight_unpowered, bodyweight_unpowered, exoMass_shank, exoMass_foot, 'Sim 3');

problemSim3 = BIOROB2024.walking2D_fixedsteprate( ...
    model, Wtrack, resultFile_sim3_walking, trackingData_powered, ...
    targetSpeed_sim2, targetDuration_sim2, isSymmetric, resultFile_sim2_walking, 1);

resultSim3 = solvePoweredSim(problemSim3, resultFile_sim3_walking, 'Sim 3', maxIter_standard);

figure();
resultSim3.problem.model.showStick( ...
    resultSim3.X(resultSim3.problem.idx.states), [], 0, 0, 0, 0);
title('Sim 3: Powered exoskeleton (default Bezier params)');

metCost_sim3 = resultSim3.problem.getMetabolicCost(resultSim3.X);
fprintf('Sim 3 metabolic cost: %.4f\n', metCost_sim3);



%% ══════════════════════════════════════════════════════════════════════════════
%% SIM 4a: OPTIMISED params, unpowered tracking (imported from bilevel)
%% ══════════════════════════════════════════════════════════════════════════════
fprintf('\n========== SIM 4a: Optimised params, unpowered tracking ==========\n');

if exist([resultFile_sim4a '.mat'], 'file')
    fprintf('Sim 4a solution already exists - loading.\n');
    tmp = load(resultFile_sim4a);
    resultSim4a = tmp.result;
else
    assert(exist(bilevelResultFile, 'file') == 2, ...
        'Bilevel result file not found:\n  %s', bilevelResultFile);
    fprintf('Importing bilevel result:\n  %s\n', bilevelResultFile);

    tmp = load(bilevelResultFile);

    if isfield(tmp, 'result')
        resultSim4a = tmp.result;
    elseif isfield(tmp, 'resultSim4')
        resultSim4a = tmp.resultSim4;
    else
        error('Unexpected variables in %s: %s', ...
            bilevelResultFile, strjoin(fieldnames(tmp), ', '));
    end

    resultSim4a.save(resultFile_sim4a);
end

figure();
resultSim4a.problem.model.showStick( ...
    resultSim4a.X(resultSim4a.problem.idx.states), [], 0, 0, 0, 0);
title('Sim 4a: Optimised params, unpowered tracking (bilevel result)');

metCost_sim4a = resultSim4a.problem.getMetabolicCost(resultSim4a.X);
fprintf('Sim 4a metabolic cost: %.4f\n', metCost_sim4a);

%% ══════════════════════════════════════════════════════════════════════════════
%% SIM 4b: OPTIMIZED params, measured optimized-condition tracking
%% ══════════════════════════════════════════════════════════════════════════════
fprintf('\n========== SIM 4b: Optimized params, optimized-condition tracking ==========\n');

trackingData_optimized = TrackingData.loadStruct(fullfile(path2repo, dataFolder, mocapFile_optimized));
bodyweight_optimized = trackingData_optimized.participantMass;
bodyheight_optimized = trackingData_optimized.participantHeight;

clear model
model = buildExoModel(startAngle, endAngle, minActuatedTorque, ...
    0.75 * bodyweight_optimized, optSkew, optConcavity, modelFile, ...
    bodyheight_optimized, bodyweight_optimized, exoMass_shank, exoMass_foot, 'Sim 4b');

if isempty(Weffort_sim4b)
    fprintf('Sim 4b weights: Wtrack = %.2f (Weffort unchanged)\n', Wtrack_sim4b);
    problemSim4b = BIOROB2024.walking2D_fixedsteprate( ...
        model, Wtrack_sim4b, resultFile_sim4b, trackingData_optimized, ...
        targetSpeed_sim2, targetDuration_sim2, isSymmetric, resultFile_sim4a, 1);
else
    fprintf('Sim 4b weights: Wtrack = %.2f, Weffort = %.2f\n', ...
        Wtrack_sim4b, Weffort_sim4b);
    problemSim4b = BIOROB2024.walking2D_fixedsteprate( ...
        model, Wtrack_sim4b, resultFile_sim4b, trackingData_optimized, ...
        targetSpeed_sim2, targetDuration_sim2, isSymmetric, resultFile_sim4a, 1, ...
        Weffort_sim4b);
end

resultSim4b = solvePoweredSim(problemSim4b, resultFile_sim4b, 'Sim 4b', maxIter_standard);

figure();
resultSim4b.problem.model.showStick( ...
    resultSim4b.X(resultSim4b.problem.idx.states), [], 0, 0, 0, 0);
title(sprintf('Sim 4b: Optimized params, optimized tracking (%s)', weightTag));

metCost_sim4b = resultSim4b.problem.getMetabolicCost(resultSim4b.X);
fprintf('Sim 4b metabolic cost: %.4f\n', metCost_sim4b);

%% ══════════════════════════════════════════════════════════════════════════════
%% Summary
%% ══════════════════════════════════════════════════════════════════════════════
fprintf('\n========== DONE ==========\n');

fprintf('\n--- Participant mass / height per tracking file ---\n');
fprintf('  no-exo    : %.2f kg, %.3f m\n', bodyweight_noExo, bodyheight_noExo);
fprintf('  unpowered : %.2f kg, %.3f m\n', bodyweight_unpowered, bodyheight_unpowered);
fprintf('  optimized : %.2f kg, %.3f m\n', bodyweight_optimized, bodyheight_optimized);

fprintf('\n--- Controller parameters ---\n');
fprintf('  default   : skewD=%.4f skewP=%.4f concD=%.4f concP=%.4f\n', ...
    defaultSkew(1), defaultSkew(2), defaultConcavity(1), defaultConcavity(2));
fprintf('  optimized : skewD=%.4f skewP=%.4f concD=%.4f concP=%.4f\n', ...
    optSkew(1), optSkew(2), optConcavity(1), optConcavity(2));

fprintf('\n--- Metabolic cost ---\n');
fprintf('  Sim 1  (no exo)                     : %.4f\n', metCost_sim1);
fprintf('  Sim 2  (unpowered exo)              : %.4f\n', metCost_sim2);
fprintf('  Sim 3  (powered, default)           : %.4f\n', metCost_sim3);
fprintf('  Sim 4a (optimized, unpowered trk)   : %.4f\n', metCost_sim4a);
fprintf('  Sim 4b (optimized, opt trk, %-9s): %.4f\n', weightTag, metCost_sim4b);

fprintf('\n--- Cost reduction vs Sim 2 (unpowered) ---\n');
fprintf('  Sim 3  : %+.2f %%\n', 100*(metCost_sim3  - metCost_sim2)/metCost_sim2);
fprintf('  Sim 4a : %+.2f %%\n', 100*(metCost_sim4a - metCost_sim2)/metCost_sim2);
fprintf('  Sim 4b : %+.2f %%\n', 100*(metCost_sim4b - metCost_sim2)/metCost_sim2);

fprintf('\n--- Sim 4b vs Sim 4a ---\n');
fprintf('  difference : %+.4f (%+.2f %%)\n', ...
    metCost_sim4b - metCost_sim4a, ...
    100*(metCost_sim4b - metCost_sim4a)/metCost_sim4a);
















%% ── Local functions ──────────────────────────────────────────────────────────

function model = buildExoModel(startAngle, endAngle, minActuatedTorque, peakTorque, ...
        skew, concavity, modelFile, bodyheight, bodyweight, ...
        exoMass_shank, exoMass_foot, label)
%> Build a Gait2dc_HumoAnkle model, re-apply exo extra mass, verify total mass.

    model = Gait2dc_HumoAnkle( ...
        startAngle, endAngle, minActuatedTorque, peakTorque, ...
        skew, concavity, modelFile, bodyheight, bodyweight);

    gait2dc('Set', 'Extra Mass', [2, exoMass_shank, 0, 0]);
    gait2dc('Set', 'Extra Mass', [3, exoMass_foot,  0, 0]);

    expectedMass = bodyweight + 2*exoMass_shank + 2*exoMass_foot;
    actualMass   = gait2dc('Get', 'Total Mass');
    fprintf('%s total mass: %.2f kg (expected %.2f), peakTorque = %.2f Nm\n', ...
        label, actualMass, expectedMass, peakTorque);

    assert(abs(actualMass - expectedMass) < 0.01, ...
        '%s: extra mass not properly applied.', label);
end


function result = solvePoweredSim(problem, resultFile, label, maxIter)
%> Solve with IPOPT, capturing output via diary so the iteration table still
%> prints live, then parse the exit status. Loads from disk if already solved.

    if exist([resultFile '.mat'], 'file')
        fprintf('%s solution already exists - loading.\n', label);
        tmp = load(resultFile);
        result = tmp.result;
        return
    end

    diaryFile      = [tempname '.iplog'];
    prevDiaryFile  = get(0, 'DiaryFile');
    prevDiaryState = strcmp(get(0, 'Diary'), 'on');
    if prevDiaryState, diary off; end
    diary(diaryFile); diary on;

    solver = IPOPT();
    solver.setOptionField('max_iter', maxIter);

    threwException = false;
    errMsg = '';
    result = [];
    try
        result = solver.solve(problem);
    catch ME
        diary off;
        threwException = true;
        errMsg = ME.message;
    end
    diary off;

    if prevDiaryState, diary(prevDiaryFile); diary on; end

    solverOutput = '';
    if exist(diaryFile, 'file')
        fid = fopen(diaryFile, 'r');
        if fid > 0
            solverOutput = fread(fid, '*char')';
            fclose(fid);
        end
        try, delete(diaryFile); catch, end
    end

    if threwException
        error('%s raised MATLAB exception: %s\nAborting.', label, errMsg);
    end

    isOptimal    = contains(solverOutput, 'Optimal Solution Found');
    isAcceptable = contains(solverOutput, 'Solved To Acceptable Level');

    if ~(isOptimal || isAcceptable)
        error('%s did not converge. Aborting.', label);
    end

    result.save(resultFile);
    if isOptimal
        fprintf('%s converged: Optimal Solution Found\n', label);
    else
        fprintf('%s converged: Solved To Acceptable Level\n', label);
    end
end
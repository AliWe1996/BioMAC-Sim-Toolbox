%======================================================================
%> @file runMain_P2.m
%> @brief Bilevel pipeline using CMA-ES for the outer loop.
%>
%> Participant is selected by editing the mocap filenames and result
%> folder in the configuration section below.
%>
%> Stage 0:  Standing
%> Sim 1:    Walking without exoskeleton
%> Sim 2:    Walking with unpowered exoskeleton
%> Sim 3:    Walking with powered exoskeleton, default Bezier parameters
%> Sim 4:    Walking with powered exoskeleton, CMA-ES-optimised Bezier parameters
%>
%> The Bayesian optimisation version of this pipeline is Runmain_BO_P2.m.
%======================================================================

clear all
close all
clc

%% ── Configuration ────────────────────────────────────────────────────────────

path2repo = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(genpath(path2repo));

% Paths
dataFolder = 'data/ExoBilevel';
modelFile    = 'gait2dc_par.xls';
resultFolder = 'results/BIOROB24/Par4_3';   % per-participant subfolder

% Mocap files
mocapFile_noExo     = 'par4_NoExoWalking.mat';
mocapFile_unpowered = 'par4_ExoBaseline.mat';
mocapFile_powered = 'par4_ExoDefault.mat';

% Exoskeleton mass (paper: 1.4 kg/leg total, split shank/foot)
exoMass_shank = 0.7;  
exoMass_foot  = 0.7;  

% Tracking weight + symmetry
Wtrack      = 1;
isSymmetric = 1;

% true re-solves every stage; false reuses saved results.
forceColdStart = false;

% Build absolute paths
resultFolderAbs = fullfile(path2repo, resultFolder);
if ~exist(resultFolderAbs, 'dir'), mkdir(resultFolderAbs); end

resultFile_standing      = fullfile(resultFolderAbs, 'sim_standing');
resultFile_sim1_walking  = fullfile(resultFolderAbs, 'sim1_no_exo_walking');
resultFile_sim2_walking  = fullfile(resultFolderAbs, 'sim2_unpowered_walking');
resultFile_sim3_walking  = fullfile(resultFolderAbs, 'sim3_powered_default_walking');
resultFile_bilevel_inner = fullfile(resultFolderAbs, 'bilevel_inner');
bilevelLogFile           = fullfile(resultFolderAbs, 'bilevel_log.csv');
bilevelSamplesFolder     = fullfile(resultFolderAbs, 'bilevel_samples');
if ~exist(bilevelSamplesFolder, 'dir'), mkdir(bilevelSamplesFolder); end

%% ══════════════════════════════════════════════════════════════════════════════
%% STAGE 0: STANDING
%% ══════════════════════════════════════════════════════════════════════════════

fprintf('\n========== STAGE 0: Standing ==========\n');

trackingData_sim1 = TrackingData.loadStruct(fullfile(path2repo, dataFolder, mocapFile_noExo));
bodyweight = trackingData_sim1.participantMass;
bodyheight = trackingData_sim1.participantHeight;

clear model
model = Gait2dc(modelFile, bodyheight, bodyweight);

fprintf('Standing total mass: %.2f kg (expected %.2f)\n', ...
    gait2dc('Get', 'Total Mass'), bodyweight);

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

fprintf('Sim 1 total mass (pre-build): %.2f kg (expected %.2f)\n', ...
    gait2dc('Get', 'Total Mass'), bodyweight);

targetDuration_sim1 = trackingData_sim1.variables.mean{ ...
    strcmp(trackingData_sim1.variables.name, 'dur')};
targetSpeed_sim1 = trackingData_sim1.extractData('speed', 'speed').variables.mean{1};

isExo_sim1   = 0;
initialGuess = resultFile_standing;

problemSim1 = BIOROB2024.walking2D_fixedsteprate( ...
    model, Wtrack, resultFile_sim1_walking, trackingData_sim1, ...
    targetSpeed_sim1, targetDuration_sim1, isSymmetric, initialGuess, isExo_sim1);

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

trackingData_sim2 = TrackingData.loadStruct(fullfile(path2repo, dataFolder, mocapFile_unpowered));
bodyweight_sim2 = trackingData_sim2.participantMass;
bodyheight_sim2 = trackingData_sim2.participantHeight;

clear model
model = Gait2dc(modelFile, bodyheight_sim2, bodyweight_sim2);

gait2dc('Set', 'Extra Mass', [2, exoMass_shank, 0, 0]);
gait2dc('Set', 'Extra Mass', [3, exoMass_foot,  0, 0]);

expectedMass_sim2 = bodyweight_sim2 + 2*exoMass_shank + 2*exoMass_foot;
fprintf('Sim 2 total mass: %.2f kg (expected %.2f)\n', ...
    gait2dc('Get', 'Total Mass'), expectedMass_sim2);

targetDuration_sim2 = trackingData_sim2.variables.mean{ ...
    strcmp(trackingData_sim2.variables.name, 'dur')};
targetSpeed_sim2 = trackingData_sim2.extractData('speed', 'speed').variables.mean{1};

isExo_sim2   = 0;
initialGuess = resultFile_sim1_walking;

problemSim2 = BIOROB2024.walking2D_fixedsteprate( ...
    model, Wtrack, resultFile_sim2_walking, trackingData_sim2, ...
    targetSpeed_sim2, targetDuration_sim2, isSymmetric, initialGuess, isExo_sim2);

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



%% ══════════════════════════════════════════════════════════════════════════════
%% SIM 3: POWERED-EXO WALKING with DEFAULT Bezier parameters
%% ══════════════════════════════════════════════════════════════════════════════


fprintf('\n========== SIM 3: Powered-exo walking (default Bezier) ==========\n');

trackingData_sim3 = TrackingData.loadStruct(fullfile(path2repo, dataFolder, mocapFile_powered));


defaultSkew      = [0.0, 0.0]; 
defaultConcavity = [0.4, 0.0]; 

[startAngle, endAngle] = BIOROB2024.findStartEndAngles( ...
    resultSim2.problem, resultSim2.X);

minActuatedTorque = 0.5;                       
peakTorque        = 0.75 * bodyweight_sim2;   


clear model
model = Gait2dc_HumoAnkle( ...
    startAngle, endAngle, minActuatedTorque, peakTorque, ...
    defaultSkew, defaultConcavity, modelFile, bodyheight_sim2, bodyweight_sim2);    
gait2dc('Set', 'Extra Mass', [2, exoMass_shank, 0, 0]);
gait2dc('Set', 'Extra Mass', [3, exoMass_foot,  0, 0]);


expectedMass_sim3 = bodyweight_sim2 + 2*exoMass_shank + 2*exoMass_foot;
fprintf('Sim 3 total mass: %.2f kg (expected %.2f)\n', ...
    gait2dc('Get', 'Total Mass'), expectedMass_sim3);
assert(abs(gait2dc('Get', 'Total Mass') - expectedMass_sim3) < 0.01, ...
       'Sim 3: extra mass not properly applied');


isExo_sim3   = 1;     
initialGuess = resultFile_sim2_walking;       



problemSim3 = BIOROB2024.walking2D_fixedsteprate( ...
    model, Wtrack, resultFile_sim3_walking, trackingData_sim3, ...           
    targetSpeed_sim2, targetDuration_sim2, isSymmetric, initialGuess, isExo_sim3);




% Solve with IPOPT. The solver output is checked and the script stops if it
% did not converge.


if ~exist([resultFile_sim3_walking '.mat'], 'file')
    
    diarySim3 = [tempname '.iplog'];
    prevDiaryFile  = get(0, 'DiaryFile');
    prevDiaryState = strcmp(get(0, 'Diary'), 'on');
    if prevDiaryState, diary off; end

    diary(diarySim3); diary on;

    solver = IPOPT();
    solver.setOptionField('max_iter', 40000);
    sim3MatlabException = false;
    sim3ErrMsg = '';
    try
        resultSim3 = solver.solve(problemSim3);
    catch ME
        diary off;
        sim3MatlabException = true;
        sim3ErrMsg = ME.message;
    end
    diary off;

    if prevDiaryState, diary(prevDiaryFile); diary on; end

    sim3Output = '';
    if exist(diarySim3, 'file')
        fid = fopen(diarySim3, 'r');
        if fid > 0
            sim3Output = fread(fid, '*char')';
            fclose(fid);
        end
        try, delete(diarySim3); catch, end
    end

    % Option A failure handling
    if sim3MatlabException
        error('Sim 3 raised MATLAB exception: %s\nAborting.', sim3ErrMsg);
    end

    sim3Optimal    = contains(sim3Output, 'Optimal Solution Found');
    sim3Acceptable = contains(sim3Output, 'Solved To Acceptable Level');
   

    if ~(sim3Optimal || sim3Acceptable)
        error('Sim 3 (powered, default params) did not converge. Aborting.');
    end

    resultSim3.save(resultFile_sim3_walking);
    if sim3Optimal
        fprintf('Sim 3 converged: Optimal Solution Found\n');
    else
        fprintf('Sim 3 converged: Solved To Acceptable Level\n');
    end

else
    fprintf('Sim 3 walking solution already exists - loading.\n');
    tmp = load(resultFile_sim3_walking);
    resultSim3 = tmp.result;
end

figure();
resultSim3.problem.model.showStick( ...
    resultSim3.X(resultSim3.problem.idx.states), [], 0, 0, 0, 0);
title('Sim 3: Walking with powered exoskeleton (default Bezier params)');

metCost_sim3 = resultSim3.problem.getMetabolicCost(resultSim3.X);
fprintf('Sim 3 metabolic cost: %.4f\n', metCost_sim3);



% Comparison so far
fprintf('\n--- Metabolic cost comparison (pre-bilevel) ---\n');
fprintf('  Sim 1 (no exo):           %.4f\n', metCost_sim1);
fprintf('  Sim 2 (unpowered exo):    %.4f\n', metCost_sim2);
fprintf('  Sim 3 (powered, default): %.4f\n', metCost_sim3);



%% ══════════════════════════════════════════════════════════════════════════════
%% BILEVEL: CMA-ES search of the exoskeleton parameters
%% ══════════════════════════════════════════════════════════════════════════════
%% Outer loop: CMA-ES over [skewD, skewP, concD, concP] in [-1, 1]
%% ══════════════════════════════════════════════════════════════════════════════

fprintf('\n========== BILEVEL: CMA-ES exo parameter search ==========\n');

if forceColdStart
    fprintf('forceColdStart=true: bilevel starts fresh from nominal seed.\n');
end


trackingDataPath_sim2 = fullfile(path2repo, dataFolder, mocapFile_unpowered);


BestSol = BIOROB2024.runBilevel_P2( ...
    resultSim2, modelFile, trackingDataPath_sim2, ...
    targetSpeed_sim2, targetDuration_sim2, isSymmetric, ...
    resultFile_sim3_walking, resultFile_bilevel_inner, ...
    bilevelLogFile, bilevelSamplesFolder, ...
    exoMass_shank, exoMass_foot, ...
    forceColdStart);


%% ── Extract the full result object for the best converged sample ────────

T = readtable(bilevelLogFile);
T = T(T.converged == 1, :);          
[~, bestIdx] = min(T.metCost);
bestTag = T.sampleTag{bestIdx};

bestSampleFile = fullfile(bilevelSamplesFolder, ['sample_' bestTag '.mat']);
tmp = load(bestSampleFile);
resultSim4 = tmp.result;             


save(fullfile(resultFolderAbs, 'sim4_powered_optimal_walking.mat'), 'resultSim4');
fprintf('Best sample: %s, cost = %.4f, saved as resultSim4.\n', bestTag, T.metCost(bestIdx));


%% ══════════════════════════════════════════════════════════════════════════════
%% Final summary
%% ══════════════════════════════════════════════════════════════════════════════

fprintf('\n========== DONE ==========\n');
fprintf('Best Bezier parameters: skewD=%.3f skewP=%.3f concD=%.3f concP=%.3f\n', ...
    BestSol.Position(1), BestSol.Position(2), ...
    BestSol.Position(3), BestSol.Position(4));
fprintf('\n--- Final metabolic cost comparison ---\n');
fprintf('  Sim 1 (no exo):              %.4f\n', metCost_sim1);
fprintf('  Sim 2 (unpowered exo):       %.4f\n', metCost_sim2);
fprintf('  Sim 3 (powered, default):    %.4f\n', metCost_sim3);
fprintf('  Sim 4 (powered, optimized):  %.4f  <- bilevel best\n', BestSol.Cost);

fprintf('\nLog file: %s\n', bilevelLogFile);
fprintf('Per-sample results: %s\n', bilevelSamplesFolder);
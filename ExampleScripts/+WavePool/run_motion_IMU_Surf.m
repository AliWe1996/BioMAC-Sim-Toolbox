%======================================================================
%> @file +WavePool/run_motion_IMU_Surf.m
%> @brief Function to do simulation with IMU tracking for Surfing
%>         specified for WavePool study
%> @details
%> Function to do static and dynamic simulations for surfing.
%> So far, only simulations for a static position has been performed.
%>
%>
%> @author Alexander Weiss
%> @date December, 2025
%>---------------------------------------------------------------------
%> adapted from:
%>
%> @file +IMUTracking3D/run_motion_IMU_Surf.m
%> @brief Function to do simulation with IMU tracking for Surfing
%>
%> @author Alexander Weiss
%> @date May, 2024
%======================================================================

%======================================================================
%> @brief Function to do simulation with IMU tracking for Surfing
%>
%> @param  workDirectory    String: Current work directory
%> @param  iPar             Int: Number of subject
%> @param  iView            Int: Number of camera view
%> @param  WEffort          String: Weight of muscle effort term in objective
%> @param  WTrans           String: Weight of pelvis translation term in objective
%> @param  WAcc             String: Weight of acceleration tracking term in objective
%> @param  WGyro            String: Weight of gyroscope tracking term in objective
%> @param  WAngles          String: Weight of joint angles (from HPE) tracking term in objective
%> @param  WReg             String: Weight of the regularization term in objective
%> @param  doStanding       0 or 1: do standing simulation
%> @param  nNodes           Int: Number of nodes
%======================================================================
function run_motion_IMU_Surf(workDirectory, iPar, iSes, curRearFoot, curBT, iTrial, WEffort, WTrans, WAcc, WGyro, WAngles, WReg, WMinDist, doStanding, nNodes)

close all

% Flags
doShowResults = 0; 
run_iter = 10000;  

% Fixed settings
date = datetime('today');%22-Feb-2026');
dataFolder          = ['data' filesep 'SurfingData']; % Relative from the work directory
dataFolderIMU       = 'Data_IMU_LS';
dataFolderPE        = 'Data_Angle_LS';    %orejoint_angles_participant_03_Surf_Session1_Trial4_3D_allFile_clip_SurfCycle_Trial4_tracking
dataInfoFile_PE     = sprintf(['participant_0%s', filesep, 'joint_angles_participant_0%s_Surf_Session%s_Trial%s_3D_allFile_clip_SurfCycle_Trial%s_tracking.mat'], int2str(iPar), int2str(iPar), int2str(iSes), int2str(iTrial), int2str(iTrial));                     % IMU tracking File
dataInfoFile_IMU    = sprintf(['participant_0%s', filesep, 'participant_0%s_Surf_Session%s_Trial%s_3D_allFile.mat'], int2str(iPar), int2str(iPar),int2str(iSes), int2str(iTrial));        % PE tracking file
modelFile           = ['Subject_05_withCP.osim'];
modelFolder         = ['src' filesep 'model' filesep 'gait3d' filesep '@Surf_model1'];
parameterFile       = ['Surf_model1_parameter.xls'];
resultFileStanding = sprintf('TestStanding_Par_0%s_%s', int2str(iPar), date);%date);%datetime(date));%  % for Par 03: '24-Mar-2026');%date);% for Par02: '02-Apr-2026');%

initFolder         = '00_InitGuess';
resultFolder       = ['results' filesep 'WavePool_Study' filesep 'FinalRes'];  % Relative from the path of the repository
resultFileSurfing  = sprintf('Surfing_WavePool_WAcc_%s_WGyro_%s_WAngle_%s_Date_%s_Par_%s_Ses_%s_Trial_%s', WAcc, WGyro, WAngles, date, int2str(iPar), int2str(iSes), int2str(iTrial));
resultFileSurfing  = [workDirectory filesep resultFolder filesep resultFileSurfing];

% Get absolute file names
resultFileStanding = [workDirectory filesep resultFolder filesep resultFileStanding];
dataTrackFile_IMU  = [workDirectory filesep dataFolder filesep dataFolderIMU filesep dataInfoFile_IMU];
dataTrackFile_PE   = [workDirectory filesep dataFolder filesep dataFolderPE  filesep dataInfoFile_PE];
modelFile          = '/Users/alexanderweiss/Documents/Code/BioMAC-Sim-Toolbox-Surfing/src/model/gait3d/osim_files/gait3d_pelvis213.osim' ;%[workDirectory filesep modelFolder filesep modelFile];
parameterFile      = [workDirectory filesep modelFolder filesep parameterFile];

% Create resultfolder if it does not exist
if ~exist([workDirectory,filesep,resultFolder], 'dir')
    mkdir([workDirectory,filesep,resultFolder]);
end


% Specific participant parameters
load(dataTrackFile_IMU);
bodyheight          = dataStruct.participantHeight;
bodymass            = dataStruct.participantMass;

% Surfboard specifications
center_board_foot =  [0.125,-0.05, 0.6];
long_board_axis = 1.62;
short_board_axis = 0.5;

% Create an instane of our 3D model class_slope
model = Surf_model1(modelFile, parameterFile, curRearFoot, bodyheight, bodymass);

% Surfboard axis
a = model.surfboard.boardParameters.a;
b = model.surfboard.boardParameters.b;
h = model.surfboard.boardParameters.h;


%% Standing position on surfboard (for initial guess)
if doStanding == 1

    if ~isfile([resultFileStanding, '.mat'])
        % repetitions
        nRep = 10;
        results_Standing = cell(nRep, 1);
        objSum = nan(nRep, 1);

        % for iRep = 1 : nRep
        iRep = 1;
        while iRep <= nRep

            % Define standing problem
            initialGuess = resultFileStanding;
            problemStanding = WavePool.standing3D_pelvis213_surf(model, resultFileStanding, dataTrackFile_PE, initialGuess, curRearFoot, curBT);

            % Create an object of class solver. We use most of the time the IPOPT here.
            solver = IPOPT();
            % solver.setWarmstartParams(problemStanding);

            % Change settings of the solver
            solver.setOptionField('tol', 0.00001);  % 0.001
            solver.setOptionField('constr_viol_tol', 0.00001);  % 0.001
            solver.setOptionField('max_iter', 10000);   % 5000

            % Solve the optimization problem
            results_Standing{iRep} = solver.solve(problemStanding);
            objSum(iRep) = sum([results_Standing{iRep}.problem.objectiveTerms.weightedValue]);

            %if results_Standing{iRep}.converged == 1
            iRep = iRep + 1;
            %end

        end

        % find result with minimal objective error
        [minObj, iMinObj] = min(objSum);
        resultStanding = results_Standing{iMinObj};

        % Save the result
        resultStanding.save(resultFileStanding);

    else
        resultStanding = load(resultFileStanding);
        resultStanding = resultStanding.result;
    end

    % To plot the result we have to extract the states x from the result vector X
    x = resultStanding.X(resultStanding.problem.idx.states);
    x_surf = resultStanding.X(resultStanding.problem.idx.states_surf);

    % Now, we can plot the stick figure visualizing the result
    figure();
    resultStanding.problem.model.showStick(x, x_surf, [], 1, 1, 1, 1, 1, 125, 30);
    title('3D Standing');
end


%% Surfing Movement

% Specify the optimizaton problem
W.trackTrans = str2num(WTrans);  % Weight of pelvis translation tracking term in objective
W.trackAcc   = str2num(WAcc);   % Weight of acceleration tracking term in objective
W.trackGyro  = str2num(WGyro);  % Weight of gyroscope tracking term in objective5593
W.trackAngles= str2num(WAngles);% Weight of joint angles tracking term
W.effMuscles = WEffort;         % Weight of effort term for muscles in objective (passed through as-is, not str2num''d)
W.effTorques = 1e-01;           % Weight of effort term for torques in objective
W.reg        = str2num(WReg);   % Weight of regularization term in objective180
W.minDist    = WMinDist;        % Weight of term that minimizes surfboard foot distance

if doStanding == 1
    % Initial guess from standing
    initialGuessPRE = resultFileStanding;
else
    % Test to use a previous trial as initialGuess
    initFileEnding  = sprintf('_Par_%s_InitStep.mat', int2str(iPar));
    initFolderPath  = [workDirectory filesep dataFolder filesep initFolder];
    initFiles       = dir(fullfile(initFolderPath, ['*', initFileEnding]));
    initFile = initFiles(end);
    if size(initFile,1) > 1
        warning("Folder should only contain a single InitGuess");
        keyboard
    end
    initialGuessPRE = '/Users/alexanderweiss/Documents/Code/BioMAC-Sim-Toolbox-Surfing/results/WavePool_Study/FinalRes/Surfing_WavePool_WAcc_100_WGyro_100_WAngle_0_Date_08-Jan-2026_Par_1_SecStep_1.mat';
end


% Define Surfing Problem
targetspeed = 0;
problemSurfing = WavePool.setup_motion_IMU_Surf(model,dataTrackFile_IMU,dataTrackFile_PE,...
    initialGuessPRE,resultFileSurfing,W,targetspeed,...
    nNodes, doStanding, curRearFoot, curBT);

%problemSurfing.derivativetest();

% Solve
solver = IPOPT();
solver.setOptionField('max_iter', run_iter);
solver.setOptionField('hsllib', '/usr/local/lib/libcoinhsl.dylib');
solver.setOptionField('linear_solver', 'ma57');
solver.setOptionField('tol', 0.01); %0.001
resultSurfing = solver.solve(problemSurfing);
resultSurfing.save(resultFileSurfing);

if doShowResults
    % Diagnostic block (off by default): re-simulate IMU gyro/acc signals from
    % the optimized states and plot them against the tracked IMU data, then
    % show convergence history and a full stick-figure/DOF report.

    x_surf = resultSurfing.X(resultSurfing.problem.idx.states_surf);
    ipB = find(strcmp(resultSurfing.problem.model.surfboard.states.type,'p_board') | strcmp(resultSurfing.problem.model.surfboard.states.type,'R_board'));
    ipBd = find(strcmp(resultSurfing.problem.model.surfboard.states.type,'p_board_dot') | strcmp(resultSurfing.problem.model.surfboard.states.type,'R_board_dot'));
    trackGyro = resultSurfing.problem.objectiveTerms(strcmp({resultSurfing.problem.objectiveTerms.name}, 'trackGyroSurf')).varargin{1,1};
    variables = trackGyro.variables;
    idxGyro = find(ismember(variables.type, 'gyro'));
    dlocalAll = variables.direction;
    idxSegment = ismember(variables.segment, resultSurfing.problem.model.surfboard.segments.Properties.RowNames);

    duration = resultSurfing.X(resultSurfing.problem.idx.dur); % duration T of the simulation
    nNodesDur = resultSurfing.problem.nNodesDur;
    h = duration/(nNodesDur-1);

    for iNode = 1:resultSurfing.problem.nNodes
        % determine the q and qd
        q = x_surf(ipB, iNode);
        qd = x_surf(ipBd, iNode);
        % simulate gyroscope signals
        simVarAll(iNode, :) = resultSurfing.problem.model.simuAccGyroSurf(variables, q, qd, NaN, idxSegment, [], idxGyro, dlocalAll);
    end

    %resultSurfing.problem.writeMovie(resultSurfing.X, resultSurfing.filename, [],[],{1, 1, 1, 0, 1, 140, 35});

    % Compare simulated vs. tracked gyroscope signals
    figure(); hold on;
    plot(simVarAll);
    plot(variables.mean{1,:});
    plot(variables.mean{2,:});
    plot(variables.mean{3,:});
    legend(['x_sim'; 'y_sim'; 'z_sim'; 'x_IMU'; 'y_IMU'; 'z_IMU']);
    title('Gyro');

    trackAcc = resultSurfing.problem.objectiveTerms(strcmp({resultSurfing.problem.objectiveTerms.name}, 'trackAccSurf')).varargin{1,1};
    variables = trackAcc.variables;
    idxAcc = find(ismember(variables.type, 'acc'));


    for iNode = 1:resultSurfing.problem.nNodes
        % determine the q and qd
        q = x_surf(ipB, iNode);
        qd = x_surf(ipBd, iNode);
        qdd = (x_surf(ipBd, iNode+1) - x_surf(ipBd, iNode) ) / h;
        % simulate gyroscope signals
        simVarAll(iNode, :) = resultSurfing.problem.model.simuAccGyroSurf(variables, q, qd, qdd, idxSegment, idxAcc, [], dlocalAll);
    end


    % Compare simulated vs. tracked accelerometer signals
    figure(); hold on;
    plot(simVarAll);
    plot(variables.mean{1,:});
    plot(variables.mean{2,:});
    plot(variables.mean{3,:});
    legend(['x_sim'; 'y_sim'; 'z_sim'; 'x_IMU'; 'y_IMU'; 'z_IMU']);
    title('Acc');

    x = resultSurfing.X(resultSurfing.problem.idx.states);
    settings.plotInitialGuess = 1;
    style.figureSize = [0 0 16 26];
    %resultSurfing.report(settings, style, resultFileSurfing);
    resultSurfing.problem.writeMovie(resultSurfing.X, resultSurfing.filename, [],[],{1, 1, 1, 0, 1, 140, 35});
    resultSurfing.problem.getMetabolicCost(resultSurfing.X);
    % Plot per-term and total objective value across solver iterations
    figure(); hold on;
    plot(resultSurfing.problem.objectiveTerms(1).weightedValueHist);
    plot(resultSurfing.problem.objectiveTerms(2).weightedValueHist);
    plot(sum([resultSurfing.problem.objectiveTerms.weightedValueHist], 2));
    legend({resultSurfing.problem.objectiveTerms.name, 'Sum'});

    IMUTrackingFile = dataTrackFile_IMU;

    % Adapt style to your needs
    style = struct();
    style.xLabelText  = 'Motion in \%';
    style.subFigSettings.nCol = 9;
    style.subFigSettings.width       = 5.5; % in cm
    style.subFigSettings.height      = 5;   % in cm
    style.subFigSettings.originUp    = 3;   % in cm
    style.subFigSettings.originRight = 1.5; % in cm
    style.subFigSettings.oneUp       = 1.0; % in cm
    style.subFigSettings.oneRight    = 1.5; % in cm

    dofNames = resultSurfing.problem.model.dofs.Properties.RowNames;
    idxTrans = ismember(dofNames, {'pelvis_tx', 'pelvis_ty', 'pelvis_tz'});
    settings.plotInitialGuess = 1;
    style.figureSize = [0 0 16 26];
    settings.translation = dofNames(idxTrans);
    settings.angle = dofNames(~idxTrans); % global pelvis orientation and joint angles
    settings.torque = dofNames(resultSurfing.problem.model.idxTorqueDof); % all arm DOFs
    settings.acc = resultSurfing.problem.objectiveTerms(strcmp({resultSurfing.problem.objectiveTerms.name}, 'trackAcc')).varargin{1}.variables;
    settings.gyro = resultSurfing.problem.objectiveTerms(strcmp({resultSurfing.problem.objectiveTerms.name}, 'trackGyro')).varargin{1}.variables;

    simVarTableIMU = resultSurfing.problem.extractData(resultSurfing.X, settings);%, simVarTableMarker);

    plotVarTable(simVarTableIMU, style);
    resultSurfing.problem.writeMotionToOsim(resultSurfing.X, resultSurfing.filename);

    [metCost, ~, ~, metRate, CoT] = resultSurfing.problem.getMetabolicCost(resultSurfing.X);
    fprintf('metCost: %4.3f\n', metCost);
    fprintf('metRate: %4.3f\n', metRate);
end
end
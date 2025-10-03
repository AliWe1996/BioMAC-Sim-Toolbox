%======================================================================
%> @file BIOROB2024/exoWalking.m 
%> @brief Script to test simulation with exoskeleton
%>
%> @details
%> This script was used for the 2022/2024 Exoskeleton papers, to play with and
%> test some settings. 
%>
%> @author Anne Koelewijn, Alexander Weiss
%> @date August, 2022
%======================================================================

clear all 
close all
clc

%% Settings

% Please specify the path to your repository
path2repo = what("Bio-Sim-Toolbox").path;;

% Get date
dateString = datestr(date, 'yyyy_mm_dd');

% Fixed settings
dataFolder     = 'data/BIOROB';                  % Relative from the path of the repository
modelFile      = 'gait2dc_par.xls';              % Name of our default 2D model settings (
resultFolder   = ['results/BIOROB24/P2'];        % Relative from the path of the repository

%data = dir(fullfile(rf, 'Winter*tracking.mat'));
diffMSK = 5;

for iPar = 1%numel(data)   
    % while numDiffMSK <= diffMSK
    dataFile = 'P2_T1_Anne_full_Datatracking.mat';%data(iPar).name;%'P2_T1_Anne_full_Datatracking.mat';
  
    %% Initalization 
    % Get absolute file names
    resultFileStanding    = [path2repo,filesep,resultFolder,filesep, mfilename,'_standing'];
    resultFileWalking     = [path2repo,filesep,resultFolder,filesep, mfilename,'_walking'];
    resultFileWalkingExo  = [path2repo,filesep,resultFolder,filesep, mfilename,'_walkingexo'];
    dataFile              = [path2repo,filesep,dataFolder,  filesep,dataFile];

    % Create resultfolder if it does not exist
    if ~exist([path2repo,filesep,resultFolder], 'dir')
        mkdir([path2repo,filesep,resultFolder]);
    end

    % Define current participants biometrics
    trackingData = TrackingData.loadStruct(dataFile);
    bodyweight = trackingData.subjectMass;% + randn(1, 1);% * trackingData.gravity;
    bodyheight = trackingData.subjectHeight;% + randn(1, 1) * 2;

    %% Standing: Simulate standing with minimal effort without tracking data for one point in time (static)
    % Create an instane of our 2D model class using the default settings
    clear model
    %weight = 65.3+randn(1, 1)*9.8;
    %BMI = 23.3+randn(1,1)*2.3;
    %body_length = sqrt(weight./BMI);
    %SDmusParamMatrix = 10/100*randn(14,16);
    model = Gait2dc(modelFile, bodyheight, bodyweight);
    %model = model.getSameRandomSubject(SDmusParamMatrix);

    problemStanding = BIOROB2024.standing2D(model, resultFileStanding);
    %problemStanding.derivativetest();
    
    % Create an object of class solver. We use most of the time the IPOPT here.
    solver = IPOPT();

    % Solve the optimization problem
   if exist([resultFileStanding '.mat'], 'file') == 0
        resultStanding = solver.solve(problemStanding);
        % Save the result
        resultStanding.save(resultFileStanding);
    else
        disp('Solution already exists')
        load(resultFileStanding)
        resultStanding = result;
    end

    figure();
    resultStanding.problem.model.showStick(resultStanding.X(resultStanding.problem.idx.states));
    title('2D Standing');


    %% Walking
    % Define gait cycle parameters
    targetDuration = trackingData.variables.mean{strcmp(trackingData.variables.name, 'dur')};
    targetSpeed = trackingData.extractData('speed', 'speed').variables.mean{1};

    % Define data for walking both conditions
   
    Wtrack = 1;    
    isSymmetric = 1;
    
    %% Walking without exo: Simulate walking with minimal effort while tracking data without an exo skeleton
    
    initialGuess = resultFileStanding;
    problemWalking = BIOROB2024.walking2D_fixedsteprate(model, Wtrack, resultFileWalking, trackingData, targetSpeed, targetDuration, isSymmetric, initialGuess, 0);

    solver = IPOPT(); 
    % Solve the optimization problem
    if exist([resultFileWalking '.mat'], 'file') == 0
        resultWalking = solver.solve(problemWalking);
        % Save the result
        resultWalking.save(resultFileWalking); 
    else
       resultWalking = load(resultFileWalking);
       resultWalking = resultWalking.result;
    end

    figure();
    resultWalking.problem.model.showStick(resultWalking.X(resultWalking.problem.idx.states), [], 0, 0, 0, 0);
    title('2D Walking');

    %% Walking with exo: Simulate walking with minimal effort while tracking data with an exo skeleton
    % Reload tracking data because it's somehow necessary
    trackingData = TrackingData.loadStruct(dataFile);
    targetDuration = trackingData.variables.mean{strcmp(trackingData.variables.name, 'dur')};
    targetSpeed = trackingData.extractData('speed', 'speed').variables.mean{1};
    
    %% Define concavity and skew for Bezier curve construction
     concavity = [0.4,0];
     skew = [0,0];

    [startAngle, endAngle] = BIOROB2024.findStartEndAngles(resultWalking.problem, resultWalking.X);

    % IMPROVE no hard code
    minActuatedTorque = 0.5;

    % Create model with  Negative ankle curve because of different
    % definition of Exo skeleton and our odel
    model_exo = Gait2dc_HumoAnkle(startAngle, endAngle, minActuatedTorque, (0.75*bodyweight), skew, concavity, modelFile, bodyheight, bodyweight);
    %model_exo = model1.getSameRandomSubject(SDmusParamMatrix);

    initialGuess = resultFileWalking;
    problemWalkingExo = BIOROB2024.walking2D_fixedsteprate(model_exo, Wtrack, resultFileWalkingExo, trackingData, targetSpeed, targetDuration, isSymmetric, initialGuess, 1);

    BestSol = cmaes(problemWalkingExo, skew, concavity);

    %test dorsi/plantar activation state
    idxqr = find(strcmp(problemWalking.model.states.name, 'ankle_angle_r') ==1,1);
    idxql = find(strcmp(problemWalking.model.states.name, 'ankle_angle_l') ==1,1);

    q = [resultWalking.X(resultWalking.problem.idx.states(idxqr,1:resultWalking.problem.nNodes));resultWalking.X(resultWalking.problem.idx.states(idxql,1:resultWalking.problem.nNodes))];
    dq = [0; diff(q)]*resultWalking.problem.nNodes/resultWalking.X(resultWalking.problem.idx.dur);

    state = problemWalkingExo.findExoState_atan(q, dq);
%     state_orig = problemWalkingExo.findExoState(q, dq);
    figure;
    subplot(4,1,1)
    plot(q)
    subplot(4,1,2)
    plot(dq)
    subplot(4,1,3)
    plot(state(1,:));% hold on; plot(state_orig(1,:));
    subplot(4,1,4)
    plot(state(2,:));% hold on; plot(state_orig(2,:));

    % Create solver and change solver settings
    solver = IPOPT();
    solver.setOptionField('max_iter', 40000);
    % solver.setWarmstartParams(problemWalkingExo);

    % Solve the optimization problem
    if exist([resultFileWalkingExo '.mat'], 'file') == 0
        resultWalkingExo = solver.solve(problemWalkingExo);

        %Save the result
        resultWalkingExo.save(resultFileWalkingExo);
    else
       disp('Solution already exists')
       load(resultFileWalkingExo)
       resultWalkingExo = result;
    end

    resultWalking.problem.writeMovie(resultWalking.X, resultWalking.filename,[],[],{0, 0, 0, 0});
    resultWalkingExo.problem.writeMovie(resultWalkingExo.X, resultWalkingExo.filename,[],[],{0, 0, 0, 0});    
end
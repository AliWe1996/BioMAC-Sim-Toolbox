%======================================================================
%> @file BIOROB2024/exoWalking_bilevel.m
%> @brief Script to test simulation with exoskeleton
%>
%> @details
%> This script was used for the 2022/2024 Exoskeleton paper, to play with and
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
path2repo = what("BioMAC-Sim-Toolbox").path;;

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
    bodyweight = trackingData.participantMass;% + randn(1, 1);% * trackingData.gravity;
    bodyheight = trackingData.participantHeight;% + randn(1, 1) * 2;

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

    %% Define initial concavity and skew for Bezier curve construction
    concavityPlantar = 0;
    concavityDorsi = 0.4;

    skewPlantar = 0;
    skewDorsi = 0;

    skew = [skewDorsi, skewPlantar];
    concavity = [concavityDorsi, concavityPlantar];

    % Bi-Level Optimization
    BestSol = BIOROB2024.cmaes(skew,concavity, resultWalking, modelFile, trackingData, targetSpeed, targetDuration, isSymmetric, resultFileWalking, resultFileWalkingExo, problemWalking);

    % Optimized input for CMA-ES
    optInput = BestSol.Position;
    resultWalkingExo = BestSol;

    resultWalking.problem.writeMovie(resultWalking.X, resultWalking.filename,[],[],{0, 0, 0, 0});
    resultWalkingExo.problem.writeMovie(resultWalkingExo.X, resultWalkingExo.filename,[],[],{0, 0, 0, 0});
end
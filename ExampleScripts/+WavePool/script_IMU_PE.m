%======================================================================
%> @file +WavePool/script_IMU_PE.m
%> @brief Script to run surf simulations with IMU tracking and PE angles
%>        specified for WavePool study
%>
%> @author Alexander Weiss
%> @date November, 2025
%>
%>---------------------------------------------------------------------
%> adapted from:
%>
%> @file +IMUTracking3D/script_IMU_PE.m
%> @brief Script to run surf simulations with IMU tracking and PE angles
%>
%> @author Alexander Weiss
%> @date May, 2024
%======================================================================
clear all;
close all;

workDirectory = what("BioMAC-Sim-Toolbox-Surfing").path;

% Specifiy participant parameters
participants = [1,2,3];  
session = [1,2];
trials = [1,2,3,4,5,6,7,8,9,10];
rearFeet = ["right", "right", "left"];
isBT = [0, 1, 0];

% Participants and camera view
noPar = numel(participants);    % number of participats
noSes = numel(session);         % number of session
noTrials = numel(trials);       % number of trials

% Weights for objectives
WAcc = '10'; 
WGyro = '10';
WReg = '1e-3';
WAngles = '0';
WTrans = '1';  
WEffort = 1;
WMinDist = 10; 

% Specifiy if standing should be done for initial guess or not
doStanding = 1;
% Number of collocation nodes
nNodes = 50;

% Call OCP over trials, participants and sessions
for iTrial = trials
    for iPar = participants
        % Define current rear foot and if participant surfs a backturn
        curBT = isBT(iPar);
        curRearFoot = rearFeet(iPar);
        for iSes = session     
            try
                WavePool.run_motion_IMU_Surf(workDirectory, iPar, iSes, curRearFoot, curBT, iTrial, ...
                    WEffort, WTrans, WAcc, WGyro, WAngles, WReg, WMinDist, doStanding, nNodes);
            catch
               continue
           end
        end
    end
end

clear all
close all
clc

%% Settings

% Please specify the path to your repository
% path2repo = '/home/oq86yzym/Documents/BioROB/Bio-Sim-Toolbox';
path2repo = 'C:\Users\annek\Documents\MATLAB\Bio-Sim-Toolbox';

% Fixed settings
resultFolder   = ['results/BIOROB24/P2'];        % Relative from the path of the repository
experimentFolder   = ['data\BIOROB\ComparisonData'];        % Relative from the path of the repository

%% Initalization 
% Get absolute file names
resultFileWalking     = [path2repo,filesep,resultFolder,filesep,'exoWalking_walking'];
resultFileWalkingExo  = [path2repo,filesep,resultFolder,filesep,'exoWalking_walkingexo'];
experimentFile_normal = [path2repo,filesep,experimentFolder,filesep,'P2_T1_Anne_full_Data.mat'];
experimentFile_exo = [path2repo,filesep,experimentFolder,filesep,'P2_T3_Anne_full_Data.mat'];

load(resultFileWalking);
resultWalking = result;
load(resultFileWalkingExo);
resultWalkingExo = result;

% Define current participants biometrics
bodyweight = resultWalking.problem.model.bodymass;
bodyheight = resultWalking.problem.model.bodyheight;

t = linspace(0,99);

%% Compare metCost
BIOROB.compareMetCost(resultWalking, resultWalkingExo);
  
%% Check exo state
idxqr = find(strcmp(resultWalkingExo.problem.model.states.name, 'ankle_angle_r') ==1,1);
idxql = find(strcmp(resultWalkingExo.problem.model.states.name, 'ankle_angle_l') ==1,1);
q = [resultWalkingExo.X(resultWalkingExo.problem.idx.states(idxqr,1:resultWalkingExo.problem.nNodes));resultWalkingExo.X(resultWalkingExo.problem.idx.states(idxql,1:resultWalkingExo.problem.nNodes))];
dq = [0; diff(q)]*resultWalkingExo.problem.nNodes/resultWalking.X(resultWalkingExo.problem.idx.dur);
    
state = resultWalkingExo.problem.findExoState_atan(q, dq);
figure;
subplot(3,1,1)
plot(t,q)
subplot(3,1,2)
plot(t,dq)
subplot(3,1,3)
plot(t,state(1,:));
hold on;
plot(t,state(2,:));
legend('Dorsi on', 'Plantar on')

%% Plot all joints with exo
ExoExpData = load(experimentFile_exo);
percent = linspace(0, 100, 2001); 

settings.angle         = {'hip_flexion_r','knee_angle_r', 'ankle_angle_r'};
settings.moment        = {'hip_flexion_r','knee_angle_r', 'ankle_angle_r'};
settings.GRF           = {'GRF_x_r', 'GRF_y_r'};
settings.u             = {'Iliopsoas_r', 'Glutei_r', 'Hamstrings_r', 'Rectus_r', 'Vasti_r', 'Gastroc_r', 'Soleus_r', 'TibialisAnt_r'};
settings.a             = settings.u;
settings.jointPower    = {'hip_flexion_r','knee_angle_r', 'ankle_angle_r'};

ExoSimData = resultWalkingExo.problem.extractData(resultWalkingExo.X, settings, [], 1);
[MexoSim, PexoSim] = extractExoMomentPower(resultWalkingExo.problem, resultWalkingExo.X);

% Ground reaction forces
idxFx = find(strcmp(ExoSimData.name, 'GRF_x_r') ==1);
idxFy = find(strcmp(ExoSimData.name, 'GRF_y_r') ==1);

figure (2) 
subplot (2,1,1) 
plot(percent, -ExoExpData.forceplate_all_avg(:,2),'b','LineWidth',2); hold on 
plot(percent, -ExoExpData.forceplate_all_avg(:,2)+ExoExpData.forceplate_all_std(:,2),'--b','LineWidth',1);
plot(percent, -ExoExpData.forceplate_all_avg(:,2)-ExoExpData.forceplate_all_std(:,2),'--b','LineWidth',1);
plot(t, ExoSimData.sim{idxFx},'k','LineWidth',2);
xlabel('Gait Cycle (%)')
ylabel({'Forward/Backward','(% Bodyweight)'})
yline(0,'--k');

subplot (2,1,2)
plot(percent, ExoExpData.forceplate_all_avg(:,3),'b','LineWidth',2); hold on 
plot(percent, ExoExpData.forceplate_all_avg(:,3)+ExoExpData.forceplate_all_std(:,3),'--b','LineWidth',1);
plot(percent, ExoExpData.forceplate_all_avg(:,3)-ExoExpData.forceplate_all_std(:,3),'--b','LineWidth',1);
plot(t, ExoSimData.sim{idxFy},'k','LineWidth',2);
xlabel('Gait Cycle (%)')
ylabel({'Vertical','(% Bodyweight)'})
yline(0,'--k');

sgtitle ('Force Plot')

idx = [find(and(strcmp(ExoSimData.type, 'angle') ==1,strcmp(ExoSimData.name, 'ankle_angle_r') ==1)); find(and(strcmp(ExoSimData.type, 'angle') ==1,strcmp(ExoSimData.name, 'knee_angle_r') ==1));
        find(and(strcmp(ExoSimData.type, 'angle') ==1,strcmp(ExoSimData.name, 'hip_flexion_r') ==1)) ; find(and(strcmp(ExoSimData.type, 'moment') ==1,strcmp(ExoSimData.name, 'ankle_angle_r') ==1)); 
        find(and(strcmp(ExoSimData.type, 'moment') ==1,strcmp(ExoSimData.name, 'knee_angle_r') ==1)); find(and(strcmp(ExoSimData.type, 'moment') ==1,strcmp(ExoSimData.name, 'hip_flexion_r') ==1));
        find(and(strcmp(ExoSimData.type, 'jointPower') ==1,strcmp(ExoSimData.name, 'ankle_angle_r') ==1)); find(and(strcmp(ExoSimData.type, 'jointPower') ==1,strcmp(ExoSimData.name, 'knee_angle_r') ==1));
        find(and(strcmp(ExoSimData.type, 'jointPower') ==1,strcmp(ExoSimData.name, 'hip_flexion_r') ==1)) ];

factor = [-1;1;-1;-1/bodyweight;1/bodyweight;-1/bodyweight;resultWalking.problem.model.gravity;resultWalking.problem.model.gravity;resultWalking.problem.model.gravity]; %To get same direction and units as experimental data.
    
%Kinematics and kinetics
for i= 1:9 
    figure(3)
    subplot (3,3,i)
    plot (percent,ExoExpData.opensim_all_avg(:,i),'b', 'LineWidth', 2);     
    hold on 
    plot (percent,ExoExpData.opensim_all_avg(:,i)+ExoExpData.opensim_all_std(:,i),'--b','LineWidth',1);
    plot (percent,ExoExpData.opensim_all_avg(:,i)-ExoExpData.opensim_all_std(:,i),'--b','LineWidth',1);
    plot (t, factor(i)*ExoSimData.sim{idx(i)}, 'k', 'LineWidth', 2);
    yline (0,'--k');
    xlabel ('Gait Cycle (%)')
    %Adding Y labels to the graphs
    if i <= 3
        ylabel ('Angle (deg)')
    elseif i>=7
        ylabel ('Power (W/kg)')
    else 
        ylabel ('Moment (Nm/kg)')
    end
    %Adding titles to the graphs and plotting exo lines on ankle graphs
    if i == 1
        title('Ankle')
        plot (percent,ExoExpData.exo_all_avg(:,1),'r','LineWidth', 2);   %Plotting exo position
        plot (percent,ExoExpData.exo_all_avg(:,1)+ExoExpData.exo_all_std(:,1),'--r','LineWidth', 1);
        plot (percent,ExoExpData.exo_all_avg(:,1)-ExoExpData.exo_all_std(:,1),'--r','LineWidth', 1);
    elseif i == 2
        title ('Knee') 
    elseif i == 3
        title ('Hip')
    elseif i == 4
        plot (percent,ExoExpData.exo_all_avg(:,2),'r','LineWidth', 2);   %Plotting exo torque
        plot (percent,ExoExpData.exo_all_avg(:,2)+ExoExpData.exo_all_std(:,2),'--r','LineWidth', 1);
        plot (percent,ExoExpData.exo_all_avg(:,2)-ExoExpData.exo_all_std(:,2),'--r','LineWidth', 1);
        plot (t, factor(i)*[MexoSim(1,:) MexoSim(2,:)], 'k--','LineWidth', 2);
    elseif i == 7
        plot (percent,ExoExpData.exo_all_avg(:,3),'r','LineWidth', 2);   %Plotting exo power
        plot (percent,ExoExpData.exo_all_avg(:,3)+ExoExpData.exo_all_std(:,3),'--r','LineWidth', 1);
        plot (percent,ExoExpData.exo_all_avg(:,3)-ExoExpData.exo_all_std(:,3),'--r','LineWidth', 1);
        plot (t, [PexoSim(1,:) PexoSim(2,:)]/bodyweight, 'k--','LineWidth', 2);
    end
    sgtitle (sprintf('Kinetic and Kinematic Results'))
end

%% Plot normal kinetics and kinematics 
NormExpData = load(experimentFile_normal);
NormSimData = resultWalking.problem.extractData(resultWalking.X, settings, [], 1);

%Kinematics and kinetics
for i= 1:9 
    figure(4)
    subplot (3,3,i)
    plot (percent,NormExpData.opensim_all_avg(:,i),'b', 'LineWidth', 2);     
    hold on 
    plot (percent,NormExpData.opensim_all_avg(:,i)+NormExpData.opensim_all_std(:,i),'--b','LineWidth',1);
    plot (percent,NormExpData.opensim_all_avg(:,i)-NormExpData.opensim_all_std(:,i),'--b','LineWidth',1);
    plot (t, factor(i)*NormSimData.sim{idx(i)}, 'k', 'LineWidth', 2);
    yline (0,'--k');
    xlabel ('Gait Cycle (%)')
    %Adding Y labels to the graphs
    if i <= 3
        ylabel ('Angle (deg)')
    elseif i>=7
        ylabel ('Power (W/kg)')
    else 
        ylabel ('Moment (Nm/kg)')
    end
    %Adding titles to the graphs and plotting exo lines on ankle graphs
    if i == 1
        title('Ankle')
    elseif i == 2
        title ('Knee') 
    elseif i == 3
        title ('Hip')
    end
    sgtitle (sprintf('Kinetic and Kinematic Results'))
end

%% plot difference of all kinetics and kinematics
%Kinematics and kinetics
for i= 1:9 
    figure(8)
    subplot (3,3,i)
    plot (percent,ExoExpData.opensim_all_avg(:,i)-NormExpData.opensim_all_avg(:,i),'b', 'LineWidth', 2);     
    hold on
    plot (t, factor(i)*(ExoSimData.sim{idx(i)}-NormSimData.sim{idx(i)}), 'k', 'LineWidth', 2);
    yline (0,'--k');
    xlabel ('Gait Cycle (%)')
    %Adding Y labels to the graphs
    if i <= 3
        ylabel ('Angle (deg)')
    elseif i>=7
        ylabel ('Power (W/kg)')
    else 
        ylabel ('Moment (Nm/kg)')
    end
    %Adding titles to the graphs and plotting exo lines on ankle graphs
    if i == 1
        title('Ankle')
    elseif i == 2
        title ('Knee') 
    elseif i == 3
        title ('Hip')
    end
    sgtitle (sprintf('Kinetic and Kinematic Results'))
end

%% Plot kinetics and kinematics of ankle, normal and with exo

% Ground reaction forces
figure (5) 
subplot (2,3, 1) 
plot(percent, -ExoExpData.forceplate_all_avg(:,2),'b','LineWidth',2); hold on 
plot(percent, -ExoExpData.forceplate_all_avg(:,2)+ExoExpData.forceplate_all_std(:,2),'--b','LineWidth',1);
plot(percent, -ExoExpData.forceplate_all_avg(:,2)-ExoExpData.forceplate_all_std(:,2),'--b','LineWidth',1);
plot(t, ExoSimData.sim{idxFx},'k','LineWidth',2);
xlabel('Gait Cycle (%)')
ylabel({'Forward/Backward','(% Bodyweight)'})
yline(0,'--k');

subplot(2,3, 2)
plot(percent, -NormExpData.forceplate_all_avg(:,2),'b','LineWidth',2); hold on 
plot(percent, -NormExpData.forceplate_all_avg(:,2)+NormExpData.forceplate_all_std(:,2),'--b','LineWidth',1);
plot(percent, -NormExpData.forceplate_all_avg(:,2)-NormExpData.forceplate_all_std(:,2),'--b','LineWidth',1);
plot(t, NormSimData.sim{idxFx},'k','LineWidth',2);
xlabel('Gait Cycle (%)')
ylabel({'Forward/Backward','(% Bodyweight)'})
yline(0,'--k');

subplot (2,3,4)
plot(percent, ExoExpData.forceplate_all_avg(:,3),'b','LineWidth',2); hold on 
plot(percent, ExoExpData.forceplate_all_avg(:,3)+ExoExpData.forceplate_all_std(:,3),'--b','LineWidth',1);
plot(percent, ExoExpData.forceplate_all_avg(:,3)-ExoExpData.forceplate_all_std(:,3),'--b','LineWidth',1);
plot(t, ExoSimData.sim{idxFy},'k','LineWidth',2);
xlabel('Gait Cycle (%)')
ylabel({'Vertical','(% Bodyweight)'})
yline(0,'--k');

subplot (2,3,5)
plot(percent, NormExpData.forceplate_all_avg(:,3),'b','LineWidth',2); hold on 
plot(percent, NormExpData.forceplate_all_avg(:,3)+NormExpData.forceplate_all_std(:,3),'--b','LineWidth',1);
plot(percent, NormExpData.forceplate_all_avg(:,3)-NormExpData.forceplate_all_std(:,3),'--b','LineWidth',1);
plot(t, NormSimData.sim{idxFy},'k','LineWidth',2);
xlabel('Gait Cycle (%)')
ylabel({'Vertical','(% Bodyweight)'})
yline(0,'--k');

subplot (2,3,3)
plot(percent, ExoExpData.forceplate_all_avg(:,2)-NormExpData.forceplate_all_avg(:,2),'b','LineWidth',2); hold on 
% plot(percent, ExoExpData.forceplate_all_avg(:,3)+ExoExpData.forceplate_all_std(:,3),'--b','LineWidth',1)
% plot(percent, ExoExpData.forceplate_all_avg(:,3)-ExoExpData.forceplate_all_std(:,3),'--b','LineWidth',1)
plot(t, ExoSimData.sim{idxFx}-NormSimData.sim{idxFx},'k','LineWidth',2);
xlabel('Gait Cycle (%)')
ylabel({'Forward/Backward','(% Bodyweight)'})
yline(0,'--k');
title('Difference between normal and exo walking')

subplot (2,3,6)
plot(percent, ExoExpData.forceplate_all_avg(:,3)-NormExpData.forceplate_all_avg(:,3),'b','LineWidth',2); hold on 
% plot(percent, ExoExpData.forceplate_all_avg(:,3)+ExoExpData.forceplate_all_std(:,3),'--b','LineWidth',1)
% plot(percent, ExoExpData.forceplate_all_avg(:,3)-ExoExpData.forceplate_all_std(:,3),'--b','LineWidth',1)
plot(t, ExoSimData.sim{idxFy}-NormSimData.sim{idxFy},'k','LineWidth',2);
xlabel('Gait Cycle (%)')
ylabel({'Vertical','(% Bodyweight)'})
yline(0,'--k');

sgtitle ('Force Plot')

%Kinematics and kinetics
for i= 1:3:7 
    figure(6)
    subplot (3,3,i)
    plot (percent,ExoExpData.opensim_all_avg(:,i),'b', 'LineWidth', 2);   
    hold on 
    plot (percent,ExoExpData.opensim_all_avg(:,i)+ExoExpData.opensim_all_std(:,i),'--b','LineWidth',1);
    plot (percent,ExoExpData.opensim_all_avg(:,i)-ExoExpData.opensim_all_std(:,i),'--b','LineWidth',1);
    plot (t, factor(i)*ExoSimData.sim{idx(i)}, 'k', 'LineWidth', 2);
    yline (0,'--k');
    xlabel ('Gait Cycle (%)')
    
    subplot (3,3,i+1)
    plot (percent,NormExpData.opensim_all_avg(:,i),'b', 'LineWidth', 2);     
    hold on 
    plot (percent,NormExpData.opensim_all_avg(:,i)+NormExpData.opensim_all_std(:,i),'--b','LineWidth',1);
    plot (percent,NormExpData.opensim_all_avg(:,i)-NormExpData.opensim_all_std(:,i),'--b','LineWidth',1);
    plot (t, factor(i)*NormSimData.sim{idx(i)}, 'k', 'LineWidth', 2);
    yline (0,'--k');
    xlabel ('Gait Cycle (%)')
    
    subplot (3,3,i+2)
    plot (percent,ExoExpData.opensim_all_avg(:,i) - NormExpData.opensim_all_avg(:,i),'b', 'LineWidth', 2);    
    hold on 
%     plot (percent,NormExpData.opensim_all_avg(:,i)+NormExpData.opensim_all_std(:,i),'--b','LineWidth',1)
%     plot (percent,NormExpData.opensim_all_avg(:,i)-NormExpData.opensim_all_std(:,i),'--b','LineWidth',1)
    plot (t, factor(i)*(ExoSimData.sim{idx(i)} - NormSimData.sim{idx(i)}), 'k', 'LineWidth', 2);
    yline (0,'--k');
    xlabel ('Gait Cycle (%)')
    
    %Adding Y labels to the graphs
    if i <= 3
        subplot(3,3,i)
        ylabel ('Angle (deg)')
    elseif i>=7
        subplot(3,3,i)
        ylabel ('Power (W/kg)')
    else 
        subplot(3,3,i)
        ylabel ('Moment (Nm/kg)')
    end
    %Adding titles to the graphs and plotting exo lines on ankle graphs
    if i == 1
        subplot(3,3,i)
        title('Exoskeleton Walking')
    	subplot(3,3,i+1)
        title('Normal Walking')
        subplot(3,3,i+2)
        title('Difference between Normal and Exoskeleton')
    end
    sgtitle (sprintf('Kinetic and Kinematic Results'))
end

%Exoskeleton
figure(7)
subplot (3,1,1)
hold on;
plot (percent,ExoExpData.exo_all_avg(:,1),'r','LineWidth', 2);   %Plotting exo position
plot (percent,ExoExpData.exo_all_avg(:,1)+ExoExpData.exo_all_std(:,1),'--r','LineWidth', 1);
plot (percent,ExoExpData.exo_all_avg(:,1)-ExoExpData.exo_all_std(:,1),'--r','LineWidth', 1);
plot (t, factor(1)*ExoSimData.sim{idx(1)}, 'k', 'LineWidth', 2);
yline (0,'--k');
xlabel ('Gait Cycle (%)')
ylabel ('Angle (deg)')
    
subplot (3,1,2)
plot (percent,ExoExpData.exo_all_avg(:,2),'r','LineWidth', 2);   %Plotting exo torque
hold on;
plot (percent,ExoExpData.exo_all_avg(:,2)+ExoExpData.exo_all_std(:,2),'--r','LineWidth', 1);
plot (percent,ExoExpData.exo_all_avg(:,2)-ExoExpData.exo_all_std(:,2),'--r','LineWidth', 1);
plot (t, factor(4)*[MexoSim(1,:) MexoSim(2,:)], 'k--','LineWidth', 2);
yline (0,'--k');
xlabel ('Gait Cycle (%)')
ylabel ('Moment (Nm/kg)')

subplot (3,1,3)
plot (percent,ExoExpData.exo_all_avg(:,3),'r','LineWidth', 2);   %Plotting exo power
hold on
plot (percent,ExoExpData.exo_all_avg(:,3)+ExoExpData.exo_all_std(:,3),'--r','LineWidth', 1);
plot (percent,ExoExpData.exo_all_avg(:,3)-ExoExpData.exo_all_std(:,3),'--r','LineWidth', 1);
plot (t, [PexoSim(1,:) PexoSim(2,:)]/bodyweight, 'k--','LineWidth', 2);
yline (0,'--k');
xlabel ('Gait Cycle (%)')
ylabel ('Power (W/kg)')

sgtitle (sprintf('Exoskeleton Results'))

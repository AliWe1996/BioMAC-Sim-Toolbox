%======================================================================
%> @file +Surfing/setup_motion_IMU_Surf.m
%> @brief Function to setup motion problem with IMU and PE tracking of Surfing
%>
%> @author Alexander Weiss
%> @date October, 2024
%======================================================================

% ======================================================================
%> @brief Function to setup motion problem with IMU and PE tracking
%>
%> @param   model               Gait3d: Model used for simulation
%> @param   dataFile_IMU        String: Filename containg data struct for IMU tracking
%> @param   dataFile_PE         String: Filename containg data struct for PE tracking
%> @param   initialFile         String: Result used for initial guess
%> @param   resultFile          String: Filename to log files
%> @param   W                   Struct: Weights for objective terms
%> @param   currRearFoot        String: Rear foot of the surfer
%> @param   center_board_foot   Double array: Center position of surf board relative to rear foot
%> @param   long_axis_board     Double: Long axis radius of Ellipse aka Board length in frontal plane
%> @param   short_axis_board    Double: Short axis radius of Ellipse aka Board length in sagittal plane
%> @param   doStanding          Int: Flag to specify if a standing simulation is needed or not
%> @param   nNodes              Int: Number of collocation nodes
%> @retval  problem             Collocation: Generated standing problem
% ======================================================================
function problem = setup_motion_IMU_Surf(model,dataFile_IMU, dataFile_PE,initialFile,resultFile,W,targetspeed, nNodes, doStanding, curRearFoot, curBT)

%% Number of Nodes and portion of whole movement to simulate
N = nNodes;
Euler = 'RIIa-2';

portionSim = 1;
addBoard = 1;
if curBT == 1
    addBoard = 0;
end
doSurfPos = 0;

%% Tracking Data
%TrackingData IMU
%load(dataFile_IMU);
trackingData_IMU = TrackingData.loadStruct(dataFile_IMU);
indicesStartEnd(1) = 1;
indicesStartEnd(2) = round(size(trackingData_IMU.variables.mean{1,1},1));%/portionSim);
trackingData_IMU.trimData(indicesStartEnd(1), indicesStartEnd(2)-1);
targetframes = trackingData_IMU.nSamples;
trackingData_IMU.resampleData(N);

% Extract data from GPS
load(dataFile_IMU);

lat = dataStruct.surfboard.gps(:,1);
lon = dataStruct.surfboard.gps(:,2);

vel_gps = dataStruct.surfboard.velocity;

% Update Position of pelvis IMU To 0 if not
dataStruct.variables(strcmp(dataStruct.variables.name, 'pelvis'),6).('position')(:,2) = 0.2*ones(6,1); %0.15?

save(dataFile_IMU, 'dataStruct');


if addBoard == 1
    % Step 1: Identify rows containing 'translation' in their name
    surfboard_rows = contains(dataStruct.surfboard.variables.name, 'surfboard');

    % Step 2: Remove those rows from the table
    %dataStruct.surfboard.variables(surfboard_rows, :) = [];

    dataFile_IMU_new = split(dataFile_IMU, '.mat');
    dataFile_IMU_new = [dataFile_IMU_new{1}, '_surfboard.mat'];

    surfboard_rows = any(strcmp(dataStruct.surfboard.variables.name, 'surfboard'));

    newRows = dataStruct.surfboard.variables;

    % Rotate by 90 degrees, since board NN is defined in a different way.
    saveFour = newRows(4,:).mean{1,1};
    newRows(4,:).mean{1,1} = newRows(6,:).mean{1,1};
    newRows(6,:).mean{1,1} = -saveFour;

    saveOne = newRows(1,:).mean{1,1};
    newRows(1,:).mean{1,1} = newRows(3,:).mean{1,1};
    newRows(3,:).mean{1,1} = -saveOne;

    FFS = dataStruct.surfboard.FFS;

    dataStruct.variables = newRows;

    save(dataFile_IMU_new, 'dataStruct');
end


% Convert GPS lat/lon to a local East-North-Up frame, then project onto the
% surfer's forward/right axes (estimated from the start-to-end displacement)
% to build a pelvis translation track used as an additional tracking signal.
[xEast, yNorth] = gps2enu_relative(lat, lon);

% % Step 1: Extract length of the mean vector of pelvis_tilt
pelvis_tilt_index = 1;%strcmp(dataStruct.variables.name, 'pelvis_tilt');
mean_length = length(dataStruct.variables.mean{pelvis_tilt_index});

xEast = -xEast;
% Estimate forward direction from overall motion
d = [xEast(end) - xEast(1);
    yNorth(end) - yNorth(1)];
f = d / norm(d);        % forward unit vector in EN plane
r = [f(2); -f(1)];      % right unit vector (clockwise 90 deg from forward)
% Project EN positions into the local track-aligned frame
xForward = f(1) * xEast + f(2) * yNorth;
zRight   = r(1) * xEast + r(2) * yNorth;

translation_z_mean = resample(zRight, mean_length, size(zRight,1)); % oder -
translation_x_mean = resample(xForward, mean_length, size(xForward,1));

% % Step 2: Create the new mean curve for translation_z
% t = linspace(0, 1, mean_length);  % Time vector
%translation_z_mean = cos(pi * t-pi)+1;  % Mean curve as specified
% % Step 3: Define the new row
new_row = {
    'pelvis_tz', ...  % Name
    'translation',.... % Type
    translation_z_mean, ...  % Mean
    0.01 * ones(mean_length, 1), ...  % Var
    'm' ...  % Unit
    };
new_row_x = {
    'pelvis_tx', ...  % Name
    'translation',.... % Type
    translation_x_mean, ...  % Mean
    0.1 * ones(mean_length, 1), ...  % Var
    'm' ...  % Unit
    };

headers{1} = 'name';
headers{2} = 'type';
headers{3} = 'mean';
headers{4} = 'var';
headers{5} = 'unit';

% % Step 4: Add the new row to the table
dataStruct.variables = [cell2table(new_row, 'VariableNames', headers)];
dataStruct.variables = [dataStruct.variables;cell2table(new_row_x, 'VariableNames', headers)];

dataFile_trans = strrep(dataFile_IMU, '_allFile', '_trans');
save(dataFile_trans, 'dataStruct');

clear dataStruct

%PE only if file exists
if isfile(dataFile_PE)
    load(dataFile_PE);
    for i = 2:size(dataStruct.variables.var,1)
        dataStruct.variables.var{i,1} = 0.01*ones(size(dataStruct.variables.mean{2,1},1),1);
        % Step 1: Identify rows containing 'translation' in their name
        %translation_rows = contains(dataStruct.variables.type, 'translation');
        grf_rows = contains(dataStruct.variables.type, 'GRF');

        % Step 2: Remove those rows from the table
        dataStruct.variables(grf_rows, :) = [];

        %Check if 'translation_z' already exists
        dataStruct.variables(find(strcmp(dataStruct.variables.name, 'pelvis_tz')),:) = [];
        dataStruct.variables(find(strcmp(dataStruct.variables.name, 'pelvis_tx')),:) = [];
        translation_z_exists = any(strcmp(dataStruct.variables.name, 'pelvis_tz'));

        if dataStruct.variables(find(strcmp(dataStruct.variables.name, 'pelvis_tilt')),3).('mean'){1,1}(1,1) > 0
            dataStruct.variables(find(strcmp(dataStruct.variables.name, 'pelvis_tilt')),3).('mean'){1,1} = -dataStruct.variables(find(strcmp(dataStruct.variables.name, 'pelvis_tilt')),3).('mean'){1,1}-30*(pi/180);
        elseif dataStruct.variables(find(strcmp(dataStruct.variables.name, 'pelvis_tilt')),3).('mean'){1,1}(1,1) > -40*(pi/180)
            dataStruct.variables(find(strcmp(dataStruct.variables.name, 'pelvis_tilt')),3).('mean'){1,1} = dataStruct.variables(find(strcmp(dataStruct.variables.name, 'pelvis_tilt')),3).('mean'){1,1}-30*(pi/180);
        end
        

        %grf_exists = any(strcmp(dataStruct.variables.name, 'GRF_y'));

        %if ~translation_z_exists

        % % Convert GPS lat/lon to a local East-North-Up frame, then project onto the
% surfer's forward/right axes (estimated from the start-to-end displacement)
% to build a pelvis translation track used as an additional tracking signal.
[xEast, yNorth] = gps2enu_relative(lat, lon);
        %
        % % % Step 1: Extract length of the mean vector of pelvis_tilt
        % pelvis_tilt_index = strcmp(dataStruct.variables.name, 'pelvis_tilt');
        % mean_length = length(dataStruct.variables.mean{pelvis_tilt_index});
        %
        % xEast = -xEast;
        % % Estimate forward direction from overall motion
        % d = [xEast(end) - xEast(1);
        % yNorth(end) - yNorth(1)];
        % f = d / norm(d);        % forward unit vector in EN plane
        % r = [f(2); -f(1)];      % right unit vector (clockwise 90 deg from forward)
        % % Project EN positions into the local track-aligned frame
        % xForward = f(1) * xEast + f(2) * yNorth;
        % zRight   = r(1) * xEast + r(2) * yNorth;
        %
        % translation_z_mean = resample(zRight, mean_length, size(zRight,1)); % oder -
        % translation_x_mean = resample(xForward, mean_length, size(xForward,1));
        %
        % % % Step 2: Create the new mean curve for translation_z
        % % t = linspace(0, 1, mean_length);  % Time vector
        % %translation_z_mean = cos(pi * t-pi)+1;  % Mean curve as specified
        % % % Step 3: Define the new row
        % new_row = {
        %     'pelvis_tz', ...  % Name
        %     'translation',.... % Type
        %     translation_z_mean, ...  % Mean
        %     0.01 * ones(mean_length, 1), ...  % Var
        %     'm' ...  % Unit
        %     };
        % new_row_x = {
        %     'pelvis_tx', ...  % Name
        %     'translation',.... % Type
        %     translation_x_mean, ...  % Mean
        %     0.1 * ones(mean_length, 1), ...  % Var
        %     'm' ...  % Unit
        %     };
        % % % Step 4: Add the new row to the table
        % dataStruct.variables = [dataStruct.variables; cell2table(new_row, 'VariableNames', dataStruct.variables.Properties.VariableNames)];
        % dataStruct.variables = [dataStruct.variables; cell2table(new_row_x, 'VariableNames', dataStruct.variables.Properties.VariableNames)];
        %end


        %%HERE
        % if ~grf_exists
        %     % Step 1: Extract length of the mean vector of pelvis_tilt
        %     pelvis_tilt_index = strcmp(dataStruct.variables.name, 'pelvis_tilt');
        %     mean_length = length(dataStruct.variables.mean{pelvis_tilt_index});
        %     % Step 2: Create the new mean curve for translation_z
        %     t = linspace(0, 1, mean_length);  % Time vector
        %     grf_mean = 0.5.*ones(mean_length,1);% (sin(pi*t)+1.5)*0.25;  % Mean curve as specified  0.5.*ones(mean_length,1);%
        %     % Step 3: Define the new row
        %     new_row = {
        %         'GRF_y_r', ...  % Name
        %         'GRF',.... % Type
        %         grf_mean', ...  % Mean
        %         0.2 * ones(mean_length, 1), ...  % Var
        %         'BW' ...  % Unit
        %         };
        %     new_row_2 = {
        %         'GRF_y_l', ...  % Name
        %         'GRF',.... % Type
        %         grf_mean', ...  % Mean
        %         0.2 * ones(mean_length, 1), ...  % Var
        %         'BW' ...  % Unit
        %         };
        %     % Step 4: Add the new row to the table
        %     dataStruct.variables = [dataStruct.variables; cell2table(new_row, 'VariableNames', dataStruct.variables.Properties.VariableNames)];
        %     dataStruct.variables = [dataStruct.variables; cell2table(new_row_2, 'VariableNames', dataStruct.variables.Properties.VariableNames)];
        % end
    end

    save(dataFile_PE,'dataStruct')
    % %Tracking Data PE
    trackingData_PE = TrackingData.loadStruct(dataFile_PE);
    indicesStartEnd(1) = 1;
    indicesStartEnd(2) = round(size(trackingData_PE.variables.mean{3,1},1)/portionSim);
    trackingData_PE.trimData(indicesStartEnd(1), indicesStartEnd(2)-1);
    trackingData_PE.resampleData(N);

    % Set initial state of the surf cycle
    for iInit = 2:size(trackingData_PE.variables.mean,1)
        initStateNames{iInit-1,1} = trackingData_PE.variables.name{iInit,1};
        initState(iInit-1,1) = trackingData_PE.variables.mean{iInit,1}(1,1);
        initVar(iInit-1,1) = trackingData_PE.variables.var{iInit,1}(1,1);
    end

end

% %Tracking Data Trans
trackingData_trans = TrackingData.loadStruct(dataFile_trans);
indicesStartEnd(1) = 1;
indicesStartEnd(2) = round(size(trackingData_trans.variables.mean{1,1},1)/portionSim);
trackingData_trans.trimData(indicesStartEnd(1), indicesStartEnd(2)-1);
trackingData_trans.resampleData(N);

%clear dataStruct
if addBoard == 1
    %TrackingData IMU
    trackingData_IMU_surf = TrackingData.loadStruct(dataFile_IMU_new);
    indicesStartEnd(1) = 1;
    indicesStartEnd(2) = round(size(trackingData_IMU_surf.variables.mean{1,1},1)/portionSim);
    trackingData_IMU_surf.trimData(indicesStartEnd(1), indicesStartEnd(2)-1);
    targetframes = trackingData_IMU_surf.nSamples;
    trackingData_IMU_surf.resampleData(N);
end

figure(); plot(translation_z_mean, translation_x_mean); axis equal;

%% Problem formulation
% Create the Runge-Kutta collocation problem for this model/horizon
plotLog = 1;
problem = Collocation_RK(model,N,Euler,resultFile,plotLog);

% Add variables which are optimized: start from the model's default state
% bounds, replicated over all N+1 nodes, then narrow specific DOFs below.
states_min = repmat(model.states.xmin,1,N+1);
states_max = repmat(model.states.xmax,1,N+1);
controls_min = repmat(model.controls.xmin, 1, N+1);
controls_max = repmat(model.controls.xmax, 1, N+1);
states_surf_min = repmat(model.surfboard.states.xmin,1,N+1);
states_surf_max = repmat(model.surfboard.states.xmax,1,N+1);


b = model.surfboard.boardParameters.b;

idxCPxc = model.extractState('xc');
idxCPyc = model.extractState('yc');
idxCPzc = model.extractState('zc');
p_global_x = [-7, 7];
p_global_y = [-1.5*b, 1.5*b];  % [-100*b, 100*b];
p_global_z = [-5, 5];
states_min(idxCPxc, :) = p_global_x(1);
states_max(idxCPxc, :) = p_global_x(2);
states_min(idxCPyc, :) = p_global_y(1);
states_max(idxCPyc, :) = p_global_y(2);
states_min(idxCPzc, :) = p_global_z(1);
states_max(idxCPzc, :) = p_global_z(2);

% Bounds for global coordinates
idxPelvisX = model.extractState('q', 'pelvis_tx');
idxPelvisY = model.extractState('q', 'pelvis_ty');
idxPelvisZ = model.extractState('q', 'pelvis_tz');
idxdotPelvisZ = model.extractState('qdot', 'pelvis_tz');
idxPelvisTilt = model.extractState('q', 'pelvis_tilt');
idxPelvisRot = model.extractState('q', 'pelvis_rotation');
idxPelvisObliq = model.extractState('q', 'pelvis_obliquity');
idxHipFlexR = model.extractState('q', 'hip_flexion_r');
idxHipFlexL = model.extractState('q', 'hip_flexion_l');
idxKneeFlexR = model.extractState('q', 'knee_angle_r');
idxKneeFlexL = model.extractState('q', 'knee_angle_l');
idxAnkleFlexR = model.extractState('q', 'ankle_angle_r');
idxAnkleFlexL = model.extractState('q', 'ankle_angle_l');

% Bounds for pelvis orientation
states_min(idxPelvisTilt,:) = -pi/2;
states_max(idxPelvisTilt,:) = pi/2;
states_min(idxPelvisRot,:) = -2*pi;
states_max(idxPelvisRot,:) = 2*pi;
states_min(idxPelvisObliq,:) = -pi/2;
states_max(idxPelvisObliq,:) = pi/2;

% Bounds for ankle flexion
states_min(idxAnkleFlexR,:) = -20 /180*pi;
states_max(idxAnkleFlexR,:) = 50 /180*pi;
states_min(idxAnkleFlexL,:) = -20 /180*pi;
states_max(idxAnkleFlexL,:) = 50 /180*pi;

%Bounds for pelvis position
states_min(idxPelvisX,:) = -7;
states_max(idxPelvisX,:) = 7;
states_min(idxPelvisZ,:) = -5;
states_max(idxPelvisZ,:) = 5;
states_min(idxPelvisY,:) = -1;
states_max(idxPelvisY,:) = 2;

% Bounds for hip joint
states_min(model.extractState('q', 'hip_adduction_r'), :)     = -40 /180*pi;
states_max(model.extractState('q', 'hip_adduction_r'), :)     = -10 /180*pi;
states_min(model.extractState('q', 'hip_rotation_r'), :)       = -40 /180*pi; %!!!
states_max(model.extractState('q', 'hip_rotation_r'), :)       =  20 /180*pi;
states_min(model.extractState('q', 'hip_adduction_l'), :)     = -40 /180*pi;
states_max(model.extractState('q', 'hip_adduction_l'), :)     = -10 /180*pi;
states_min(model.extractState('q', 'hip_rotation_l'), :)       = -40 /180*pi; %!!
states_max(model.extractState('q', 'hip_rotation_l'), :)       =  20 /180*pi;

states_max(model.extractState('q', 'hip_flexion_r'), :)       = 140 /180*pi;
states_max(model.extractState('q', 'hip_flexion_l'), :)       = 140 /180*pi;

states_min(model.extractState('q', 'hip_flexion_r'), :)       = -20 /180*pi;
states_min(model.extractState('q', 'hip_flexion_l'), :)       = -20 /180*pi;


%states_min(model.extractState('q', 'lumbar_extension'), :)       = -5 /180*pi;
%states_max(model.extractState('q', 'lumbar_extention'), :)       = 15 /180*pi;


%states_max(model.extractState('a'), :) = 100;
if isfile(dataFile_PE)
    for iInit = 2:size(trackingData_PE.variables.mean, 1)
        initStateNames{iInit-1,1} = trackingData_PE.variables.name{iInit,1};
        initState(iInit-1,1) = trackingData_PE.variables.mean{iInit,1}(1,1);
        initVar(iInit-1,1) = trackingData_PE.variables.var{iInit,1}(1,1);
    end
end

% midState = round(size(trackingData_PE.dataStruct.variables.mean{2,1},1) / 2)

% Bounds for global coordinates: Start at (x, z) = (0, 0) with rot = 0
idxPelvisX = model.extractState('q', 'pelvis_tx');
idxPelvisY = model.extractState('q', 'pelvis_ty');
idxPelvisZ = model.extractState('q', 'pelvis_tz');
idxdotPelvisZ = model.extractState('qdot', 'pelvis_tz');
idxPelvisTilt = model.extractState('q', 'pelvis_tilt');
idxPelvisRot = model.extractState('q', 'pelvis_rotation');
idxPelvisObliq = model.extractState('q', 'pelvis_obliquity');
idxHipFlexR = model.extractState('q', 'hip_flexion_r');
idxHipFlexL = model.extractState('q', 'hip_flexion_l');
idxKneeFlexR = model.extractState('q', 'knee_angle_r');
idxKneeFlexL = model.extractState('q', 'knee_angle_l');

idxCPx_global = model.extractState('xc');
idxCPy_global = model.extractState('yc');
idxCPz_global = model.extractState('zc');

idxFx_global = model.extractState('Fx');
idxFy_global = model.extractState('Fy');
idxFz_global = model.extractState('Fz');


if doSurfPos == 0
    % Constrain the first-node pose to a plausible starting posture range.
    % Ranges are hand-tuned per participant/rear-foot/back-turn (BT) combo
    % based on the observed pose-estimation data for that trial.
    % Initial state from Pose Estimation
    if strcmp(curRearFoot,'right')
        %Par01
        states_min(idxPelvisRot,1) =  -90/180*pi;
        states_max(idxPelvisRot,1) =  -70/180*pi;

        states_min(idxHipFlexR,1) = 40/180*pi;
        states_max(idxHipFlexR,1) = 60/180*pi;
        states_min(idxHipFlexL,1) = 70/180*pi;
        states_max(idxHipFlexL,1) = 90/180*pi;

        states_min(idxKneeFlexR,1) = -70/180*pi;
        states_max(idxKneeFlexR,1) = -50/180*pi;
        states_min(idxKneeFlexL,1) = -80/180*pi;
        states_max(idxKneeFlexL,1) = -60/180*pi;
       
        if curBT == 1
            %Par02
            states_min(idxPelvisRot,1) =  -90/180*pi;
            states_max(idxPelvisRot,1) =  -70/180*pi;

            states_min(idxHipFlexR,1) = 50/180*pi;
            states_max(idxHipFlexR,1) = 70/180*pi;
            states_min(idxHipFlexL,1) = 70/180*pi;
            states_max(idxHipFlexL,1) = 90/180*pi;
    
            states_min(idxKneeFlexR,1) = -90/180*pi;
            states_max(idxKneeFlexR,1) = -70/180*pi;
            states_min(idxKneeFlexL,1) = -90/180*pi;
            states_max(idxKneeFlexL,1) = -70/180*pi;
        end
        states_min(idxPelvisObliq,1) = -45/180*pi;
        states_max(idxPelvisObliq,1) = 0/180*pi;
    else %Par03
        states_min(idxPelvisRot,1) =  90/180*pi;
        states_max(idxPelvisRot,1) =  100/180*pi;

        states_min(idxHipFlexR,1) = 50/180*pi;
        states_max(idxHipFlexR,1) = 70/180*pi;
        states_min(idxHipFlexL,1) = 40/180*pi;
        states_max(idxHipFlexL,1) = 60/180*pi;

        states_min(idxKneeFlexR,1) = -70/180*pi;
        states_max(idxKneeFlexR,1) = -50/180*pi;
        states_min(idxKneeFlexL,1) = -80/180*pi;
        states_max(idxKneeFlexL,1) = -60/180*pi;

       states_min(idxPelvisObliq,1) = 0/180*pi;
       states_max(idxPelvisObliq,1) = 45/180*pi;
    end

  %  states_min(idxPelvisTilt,1) = -90/180*pi;
  %  states_max(idxPelvisTilt,1) = -50/180*pi;




    if isfile(dataFile_PE) % Take initial hip and knee angle if possible

        % states_min(idxHipFlexR,1) = initState(strcmp(initStateNames, 'hip_flexion_r'), 1) - 10*initVar(strcmp(initStateNames, 'hip_flexion_r'), 1);
        % states_max(idxHipFlexR,1) = initState(strcmp(initStateNames, 'hip_flexion_r'), 1) + 10*initVar(strcmp(initStateNames, 'hip_flexion_r'), 1);
        % states_min(idxHipFlexL,1) = initState(strcmp(initStateNames, 'hip_flexion_l'), 1) - 10*initVar(strcmp(initStateNames, 'hip_flexion_l'), 1);
        % states_max(idxHipFlexL,1) = initState(strcmp(initStateNames, 'hip_flexion_l'), 1) + 10*initVar(strcmp(initStateNames, 'hip_flexion_l'), 1);
        %
        %
        % states_min(idxKneeFlexR,1) = initState(strcmp(initStateNames, 'knee_angle_r'), 1) - 10*initVar(strcmp(initStateNames, 'knee_angle_r'), 1);
        % states_max(idxKneeFlexR,1) = initState(strcmp(initStateNames, 'knee_angle_r'), 1) + 10*initVar(strcmp(initStateNames, 'knee_angle_r'), 1);
        % states_min(idxKneeFlexL,1) = initState(strcmp(initStateNames, 'knee_angle_l'), 1) - 10*initVar(strcmp(initStateNames, 'knee_angle_l'), 1);
        % states_max(idxKneeFlexL,1) = initState(strcmp(initStateNames, 'knee_angle_l'), 1) + 10*initVar(strcmp(initStateNames, 'knee_angle_l'), 1);
        %
        % states_min(idxPelvisTilt,1) = initState(strcmp(initStateNames, 'pelvis_tilt'), 1) - 10*initVar(strcmp(initStateNames, 'pelvis_tilt'), 1);
        % states_max(idxPelvisTilt,1) = initState(strcmp(initStateNames, 'pelvis_tilt'), 1) + 10*initVar(strcmp(initStateNames, 'pelvis_tilt'), 1);
    end
end

% Bound the surfboard position/orientation states
states_surf_min(strcmp('p_board',model.surfboard.states.type),:) = -7;
states_surf_max(strcmp('p_board',model.surfboard.states.type),:) = +7;

states_surf_min(strcmp('R_board',model.surfboard.states.type),:) = -2*pi;
states_surf_max(strcmp('R_board',model.surfboard.states.type),:) = 2*pi;

% Add states and controls to problem
problem.addOptimVar('states',states_min,states_max);
problem.addOptimVar('states_surf', states_surf_min, states_surf_max);
problem.addOptimVar('controls',controls_min, controls_max);%.*20);

% Butcher Tableau for the chosen Runge-Kutta scheme; one extra state vector
% (xk*_states) is added per RK stage so the collocation constraints can use it.
[A, b, c] = WavePool.getButcherTableau(Euler);
for n_k = 1:size(A,1)
    x_states = ['xk', int2str(n_k), '_states'];
    problem.addOptimVar(x_states, states_min, states_max);
end


% Target movement duration, derived from the number of IMU samples at 1600 Hz
h = 1/1600; % 1600 Hz of IMUs
targetdur =  h*(targetframes-1);

if isfile(dataFile_PE)
    % Check if length of PE and IMU tracking data is equally long
    load(dataFile_PE);
    if abs(targetdur - dataStruct.variables.mean{1}/portionSim) > 0.3
        warning('Propably wrong cycle allocation');
        %keyboard
    end
end

problem.addOptimVar('dur',targetdur,targetdur);


% Initialize the problem with an old result specified in initialFile
problem.makeinitialguess(initialFile);

% Add tracking terms
% sensSignals = {'torso', 'femur_r', 'femur_l', 'tibia_r', 'tibia_l', 'toes_r', 'toes_l', 'ulna_r', 'ulna_l'};
trackingDataAcc = trackingData_IMU.extractData('acc');%, sensSignals);

trackingDataAcc.trimData(1, trackingDataAcc.nSamples-1); % remove last sample since it cannot be simulated wihout nNode+1 -1 for dyn FirstNode
trackingDataGyro = trackingData_IMU.extractData('gyro');%, sensSignals);

if addBoard == 1
    trackingDataAccSurf = trackingData_IMU_surf.extractData('acc');%, sensSignals);
    trackingDataAccSurf.trimData(1, trackingDataAccSurf.nSamples-1);

    trackingDataGyroSurf = trackingData_IMU_surf.extractData('gyro');%, sensSignals);

    problem.addObjective(@trackAccSurf,W.trackAcc*0.1,trackingDataAccSurf, 'varOverTime');
    problem.addObjective(@trackGyroSurf,W.trackGyro*0.1,trackingDataGyroSurf, 'varOverTime');

end

problem.addObjective(@minFootBoardDistance,W.minDist);

problem.addObjective(@trackAcc,W.trackAcc,trackingDataAcc, 'varOverTime');%
problem.addObjective(@trackGyro,W.trackGyro,trackingDataGyro, 'varOverTime');

% Add translation term
trackingDataTranslation = trackingData_trans.extractData('translation');
problem.addObjective(@trackTranslations,W.trackTrans,trackingDataTranslation);

% Add tracking terms
AngleSignals = {'pelvis_rotation', 'pelvis_tilt', 'hip_flexion_r', 'knee_angle_r', 'hip_flexion_l', 'knee_angle_l', 'arm_add_r', 'arm_add_l', 'elbow_flex_r', 'elbow_flex_l'};

if isfile(dataFile_PE)
    trackingDataAngles = trackingData_PE.extractData('angle', AngleSignals);
    trackingDataAngles.trimData(1, trackingDataAngles.nSamples); % remove last sample since it cannot be simulated wihout
    problem.addObjective(@trackAngles,W.trackAngles,trackingDataAngles);
end

% Add effort terms
speedWeighting = 0;
problem.addObjective(@effortTermMusclesAct,W.effMuscles,'volumeweighted',3);%,speedWeighting);
problem.addObjective(@effortTermTorques,W.effTorques,2);%, speedWeighting);%volumeweighted

% Add regularization terms
problem.addObjective(@regTerm,W.reg)
problem.addObjective(@regTerm_surf,W.reg)

% % % Add constraints
problem.addConstraint(@dynamicsFirstNodeConstraint,model.constraints.fmin,model.constraints.fmax)
problem.addConstraint(@dynamicsFirstNodeConstraintSurf,zeros(6,1), zeros(6,1))

%problem.addConstraint(@dynamicConstraints,repmat(model.constraints.fmin,1,N-1),repmat(model.constraints.fmax,1,N-1)) %-1)
problem.addConstraint(@dynamicConstraintsRK,repmat(model.constraints.fmin,size(A,1)+1,N-1),repmat(model.constraints.fmax,size(A,1)+1,N-1), Euler)
problem.addConstraint(@dynamicConstraintsSurf,zeros((N-1)*6,1),zeros((N-1)*6,1))
%problem.addConstraint(@maintainFootOnPlane, zeros(1,3*N),zeros(1,3*N), model.surfboard.curRearFoot) % not used

NcontactConstraints = 3*model.nCPs;
problem.addConstraint(@contactSurfboardConstraintNEW, zeros(1,NcontactConstraints*(nNodes)), zeros(1,NcontactConstraints*(nNodes)))

end
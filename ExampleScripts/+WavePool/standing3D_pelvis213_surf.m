%======================================================================
%> @file +Ronja/standing3D_pelvis213_surfModel.m
%> @brief Function to specify the optimization problem for 3D static standing on
%>         the surfboard prior to surfing simulations
%>
%> @author Ronja Moeser
%> @date Dezember, 2024
%>
%>---------------------------------------------------------------------
%> adapted from:
%>
%> @file IntroductionExamples/standing3D_pelvis213_surf.m
%> @brief Function to specify the optimization problem for 3D standing
%>         prior to surfing simulations
%>
%> @author Alexander Weiss
%> @date June, 2024
%======================================================================

% ======================================================================
%> @brief Function to specify the optimization problem for 3D standing standing
%>
%> @param   model               Gait3d: Model which should be used for the simulation
%> @param   resultfile          String: Name of the resultfile including path
%> @param   trackingData_PE     String: Name of tracking data from PE file to define initial state
%> @param   initialGuess        String: Name of initial guess file
%> @retval  problem             Collocation: Optimization problem for 3D standing
% ======================================================================
function problem = standing3D_pelvis213_surf(model, resultfile, trackingData_PE, initialGuess, curRearFoot, curBT)

%% Fixed settings
% Number of collocation nodes is one since we want to simulate static standing 
% at one time point
nNodes = 1;   
% Discretization method is unimportant here since we do not have to compute deriatives. 
% However, most of the time we use backard euler which is encoded with 'BE'.
Euler = 'BE';
% We usually use the name of the resultfile for the name of the logfile
logfile = resultfile;
% We want to plot intermediate results during solving of the problem.
plotLog = 1;

doSurfPos = 1;

%% Create collocation problem
problem = Collocation(model, nNodes, Euler, logfile, plotLog);


%% Add states and controls including their bounds and initial values to the problem
% Get upper and lower bounds for the states
xmin = model.states.xmin;
xmax = model.states.xmax;

if isfile(trackingData_PE)
    if ~strcmp(trackingData_PE,'')
        trackingData_PE = load(trackingData_PE);
        for iInit = 2:size(trackingData_PE.dataStruct.variables.mean, 1)
            initStateNames{iInit-1,1} = trackingData_PE.dataStruct.variables.name{iInit,1};
            initState(iInit-1,1) = trackingData_PE.dataStruct.variables.mean{iInit,1}(1,1);
            initVar(iInit-1,1) = trackingData_PE.dataStruct.variables.var{iInit,1}(1,1); %0.5/50;%
        end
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


xmax(model.extractState('q', 'hip_flexion_r'), :)       = 140 /180*pi; 
xmax(model.extractState('q', 'hip_flexion_l'), :)       = 140 /180*pi;

xmin(model.extractState('q', 'hip_flexion_r'), :)       = -20 /180*pi; 
xmin(model.extractState('q', 'hip_flexion_l'), :)       = -20 /180*pi;


if doSurfPos == 1
    % Bounds tuned for an initial surf stance (bent knees/hips, board-relative
    % pelvis rotation depending on rear foot / back-turn), used to seed the
    % standing-on-board optimization close to a realistic pose.
    % Initial state from Pose Estimation
    xmin(idxPelvisTilt,1) = -80/180*pi;
    xmax(idxPelvisTilt,1) = -30/180*pi;

    xmin(idxPelvisObliq,1) = -10/180*pi;
    xmax(idxPelvisObliq,1) = 10/180*pi;

    if curBT == 1
        xmin(idxPelvisRot,1) = -60/180*pi;
        xmax(idxPelvisRot,1) = -30/180*pi;
    else
        if strcmp(curRearFoot, "right")
            xmin(idxPelvisRot,1) = -180/180*pi;
            xmax(idxPelvisRot,1) = -160/180*pi;
        else
            xmin(idxPelvisRot,1) = 140/180*pi; %TESTING
            xmax(idxPelvisRot,1) = 170/180*pi; %TESTING
        end
    end

    % if exist('trackingData_PE', 'var')
    %     xmin(idxHipFlexR,1) = initState(strcmp(initStateNames, 'hip_flexion_r'), 1) - 50*initVar(strcmp(initStateNames, 'hip_flexion_r'), 1);
    %     xmax(idxHipFlexR,1) = initState(strcmp(initStateNames, 'hip_flexion_r'), 1) + 50*initVar(strcmp(initStateNames, 'hip_flexion_r'), 1);
    %     xmin(idxHipFlexL,1) = initState(strcmp(initStateNames, 'hip_flexion_l'), 1) - 50*initVar(strcmp(initStateNames, 'hip_flexion_l'), 1);
    %     xmax(idxHipFlexL,1) = initState(strcmp(initStateNames, 'hip_flexion_l'), 1) + 50*initVar(strcmp(initStateNames, 'hip_flexion_l'), 1);
    % 
    %     xmin(idxKneeFlexR,1) = initState(strcmp(initStateNames, 'knee_angle_r'), 1) - 20*initVar(strcmp(initStateNames, 'knee_angle_r'), 1);
    %     xmax(idxKneeFlexR,1) = initState(strcmp(initStateNames, 'knee_angle_r'), 1) + 20*initVar(strcmp(initStateNames, 'knee_angle_r'), 1);
    %     xmin(idxKneeFlexL,1) = initState(strcmp(initStateNames, 'knee_angle_l'), 1) - 20*initVar(strcmp(initStateNames, 'knee_angle_l'), 1);
    %     xmax(idxKneeFlexL,1) = initState(strcmp(initStateNames, 'knee_angle_l'), 1) + 20*initVar(strcmp(initStateNames, 'knee_angle_l'), 1);
    % else
        xmin(idxHipFlexR,1) = 120/180*pi;
        xmax(idxHipFlexR,1) = 140/180*pi;
        xmin(idxHipFlexL,1) = 120/180*pi;
        xmax(idxHipFlexL,1) = 140/180*pi;
       
        xmin(idxKneeFlexR,1) = -90/180*pi;
        xmax(idxKneeFlexR,1) = -45/180*pi;
        xmin(idxKneeFlexL,1) = -90/180*pi;
        xmax(idxKneeFlexL,1) = -45/180*pi;
    %end
    
   
    % initial guess for surf position
    xmin(model.extractState('q', 'pelvis_tx'))          =   0        ; % should be zero due to translation invariance in horizontal plane
    xmax(model.extractState('q', 'pelvis_tx'))          =   0        ;
    xmin(model.extractState('q', 'pelvis_ty'))          =   0.3     ; % pelvis should be about 1 m above ground during standing
    xmax(model.extractState('q', 'pelvis_ty'))          =   1.2     ;
    xmin(model.extractState('q', 'pelvis_tz'))          =   0       ; % should be zero due to translation invariance in horizontal plane
    xmax(model.extractState('q', 'pelvis_tz'))          =   0        ;
    xmin(model.extractState('q', {'hip_adduction_r', 'hip_adduction_l'}))     = -50 /180*pi; % some may be needed
    xmax(model.extractState('q', {'hip_adduction_r', 'hip_adduction_l'}))     = -25 /180*pi;
    xmin(model.extractState('q', {'hip_rotation_r', 'hip_rotation_l'}))       = -20 /180*pi; % should be small
    xmax(model.extractState('q', {'hip_rotation_r', 'hip_rotation_l'}))       =  30 /180*pi;
    xmin(model.extractState('q', {'ankle_angle_r', 'ankle_angle_l'}))         = 25 /180*pi; % some may be needed
    xmax(model.extractState('q', {'ankle_angle_r', 'ankle_angle_l'}))         = 50 /180*pi;
    xmin(model.extractState('q', {'subtalar_angle_r', 'subtalar_angle_l'}))   = 10 /180*pi; % some may be needed
    xmax(model.extractState('q', {'subtalar_angle_r', 'subtalar_angle_l'}))   =  45 /180*pi; %!!!!
    xmin(model.extractState('q', {'mtp_angle_r', 'mtp_angle_l'}))             = -10 /180*pi; % some may be needed
    xmax(model.extractState('q', {'mtp_angle_r', 'mtp_angle_l'}))             =  10 /180*pi;
    xmin(model.extractState('q', 'lumbar_extension'))   = -10 /180*pi; % some may be needed
    xmax(model.extractState('q', 'lumbar_extension'))   =  10 /180*pi;
    xmin(model.extractState('q', 'lumbar_bending'))     = -10 /180*pi; % should be zero due symmetry of model
    xmax(model.extractState('q', 'lumbar_bending'))     =  20 /180*pi;
    xmin(model.extractState('q', 'lumbar_rotation'))    = -10 /180*pi; % should be zero due symmetry of model
    xmax(model.extractState('q', 'lumbar_rotation'))    =  10 /180*pi;
    xmin(model.extractState('q', {'arm_flex_r', 'arm_flex_l'}))        = -20 /180*pi; % some may be needed
    xmax(model.extractState('q', {'arm_flex_r', 'arm_flex_l'}))        =  20 /180*pi;
    xmin(model.extractState('q', {'arm_add_r', 'arm_add_l'}))          = -70 /180*pi; % some may be needed
    xmax(model.extractState('q', {'arm_add_r', 'arm_add_l'}))          = -40 /180*pi;
    xmin(model.extractState('q', {'arm_rot_r', 'arm_rot_l'}))          = -88 /180*pi; % some may be needed
    xmax(model.extractState('q', {'arm_rot_r', 'arm_rot_l'}))          =  88 /180*pi;
    xmin(model.extractState('q', {'elbow_flex_r', 'elbow_flex_l'}))    = -10 /180*pi; % some may be needed
    xmax(model.extractState('q', {'elbow_flex_r', 'elbow_flex_l'}))    =  88 /180*pi;
    xmin(model.extractState('q', {'pro_sup_r', 'pro_sup_l'}))          = -10 /180*pi; % some may be needed
    xmax(model.extractState('q', {'pro_sup_r', 'pro_sup_l'}))          = 150 /180*pi;

else

% Fallback bounds for plain upright standing (not on the surfboard), used
% when doSurfPos == 0.
% initial guess for position of upright standing 
    xmin(model.extractState('q', 'pelvis_rotation'))    =   0 /180*pi; % should be zero due to rotation invariance 
    xmax(model.extractState('q', 'pelvis_rotation'))    =   0 /180*pi;
    xmin(model.extractState('q', 'pelvis_obliquity'))   = - 5 /180*pi; % should be zero due to symmetry of model
    xmax(model.extractState('q', 'pelvis_obliquity'))   =   5 /180*pi;
    xmin(model.extractState('q', 'pelvis_tilt'))        =   -10 /180*pi; % some forward or backward lean may be needed
    xmax(model.extractState('q', 'pelvis_tilt'))        =   10 /180*pi;
    xmin(model.extractState('q', 'pelvis_tx'))          =   0      ; % should be zero due to translation invariance in horizontal plane
    xmax(model.extractState('q', 'pelvis_tx'))          =   0        ;
    xmin(model.extractState('q', 'pelvis_ty'))          =   0.5         ; % pelvis should be about 1 m above ground during standing
    xmax(model.extractState('q', 'pelvis_ty'))          =   1.2         ;
    xmin(model.extractState('q', 'pelvis_tz'))          =   0       ; % should be zero due to translation invariance in horizontal plane
    xmax(model.extractState('q', 'pelvis_tz'))          =   0        ;
    xmin(model.extractState('q', {'hip_flexion_r', 'hip_flexion_l'}))         = -30 /180*pi; % some flexion may be needed
    xmax(model.extractState('q', {'hip_flexion_r', 'hip_flexion_l'}))         =  30 /180*pi;
    xmin(model.extractState('q', {'hip_adduction_r', 'hip_adduction_l'}))     = -20 /180*pi; % some may be needed
    xmax(model.extractState('q', {'hip_adduction_r', 'hip_adduction_l'}))     =  0 /180*pi;
    xmin(model.extractState('q', {'hip_rotation_r', 'hip_rotation_l'}))       = -10 /180*pi; % should be small
    xmax(model.extractState('q', {'hip_rotation_r', 'hip_rotation_l'}))       =  30 /180*pi;
    xmin(model.extractState('q', {'knee_angle_r', 'knee_angle_l'}))           = -30 /180*pi; % some flexion may be needed
    xmax(model.extractState('q', {'knee_angle_r', 'knee_angle_l'}))           =  10 /180*pi;
    xmin(model.extractState('q', {'ankle_angle_r', 'ankle_angle_l'}))         = -30 /180*pi; % some may be needed
    xmax(model.extractState('q', {'ankle_angle_r', 'ankle_angle_l'}))         =  30 /180*pi;
    xmin(model.extractState('q', {'subtalar_angle_r', 'subtalar_angle_l'}))   = -30 /180*pi; % some may be needed
    xmax(model.extractState('q', {'subtalar_angle_r', 'subtalar_angle_l'}))   =  30 /180*pi;
    xmin(model.extractState('q', {'mtp_angle_r', 'mtp_angle_l'}))             = -30 /180*pi; % some may be needed
    xmax(model.extractState('q', {'mtp_angle_r', 'mtp_angle_l'}))             =  30 /180*pi;
    xmin(model.extractState('q', 'lumbar_extension'))   = -10 /180*pi; % some may be needed
    xmax(model.extractState('q', 'lumbar_extension'))   =  10 /180*pi;
    xmin(model.extractState('q', 'lumbar_bending'))     = -10 /180*pi; % should be zero due symmetry of model
    xmax(model.extractState('q', 'lumbar_bending'))     =  10 /180*pi;
    xmin(model.extractState('q', 'lumbar_rotation'))    = -10 /180*pi; % should be zero due symmetry of model
    xmax(model.extractState('q', 'lumbar_rotation'))    =  10 /180*pi;
    xmin(model.extractState('q', {'arm_flex_r', 'arm_flex_l'}))        = -88 /180*pi; % some may be needed
    xmax(model.extractState('q', {'arm_flex_r', 'arm_flex_l'}))        =  88 /180*pi;
    xmin(model.extractState('q', {'arm_add_r', 'arm_add_l'}))          = -88 /180*pi; % some may be needed
    xmax(model.extractState('q', {'arm_add_r', 'arm_add_l'}))          =  88 /180*pi;
    xmin(model.extractState('q', {'arm_rot_r', 'arm_rot_l'}))          = -88 /180*pi; % some may be needed
    xmax(model.extractState('q', {'arm_rot_r', 'arm_rot_l'}))          =  88 /180*pi;
    xmin(model.extractState('q', {'elbow_flex_r', 'elbow_flex_l'}))    = -10 /180*pi; % some may be needed
    xmax(model.extractState('q', {'elbow_flex_r', 'elbow_flex_l'}))    =  88 /180*pi;
    xmin(model.extractState('q', {'pro_sup_r', 'pro_sup_l'}))          = -10 /180*pi; % some may be needed
    xmax(model.extractState('q', {'pro_sup_r', 'pro_sup_l'}))          = 150 /180*pi;
end


% Get a random initial guess for the states (within [xmin, xmax])
xinit = xmin + (xmax-xmin) .* rand(size(xmin));

% Surfboard state bounds: board position free within +/-0.5 m of its initial
% (zero) guess, orientation free over the full +/-180 deg range.

xinit_surf = zeros(size(problem.model.surfboard.states,1),1);
xmin_surf = zeros(size(problem.model.surfboard.states,1),1);
xmax_surf = zeros(size(problem.model.surfboard.states,1),1);

xmin_surf(strcmp('R_board',model.surfboard.states.type)) = -180*(pi/180);
xmax_surf(strcmp('R_board',model.surfboard.states.type)) = 180*(pi/180);

xmin_surf(strcmp('p_board',model.surfboard.states.type)) = xinit_surf(strcmp('p_board',model.surfboard.states.type))-0.5;
xmax_surf(strcmp('p_board',model.surfboard.states.type)) = xinit_surf(strcmp('p_board',model.surfboard.states.type))+0.5;

%% Add optimization variables to problem
% Add states to the problem using the bounds and inital values which were
% adapted above
problem.addOptimVar('states', xmin, xmax, real(xinit));

% Add surf states to the problem using ...
problem.addOptimVar('states_surf', xmin_surf, xmax_surf,real(xinit_surf));
  
% Add controls to the problem using the default bounds and neutral controls
problem.addOptimVar('controls', model.controls.xmin, model.controls.xmax, model.controls.xneutral); 

problem.addOptimVar('dur',1,1,1)

% make initialguess from previous result
% problem.makeinitialguess(initialGuess);

%% Add objective term(s) to the problem
% For this simulation, we want to minimize muscle effort but we do not want
% to track data. 
% We have one term for muscle effort, for which we use a weight of 1.
%Weff = 0.1; 
Weff = 1e-2;
% In the effort term, we use volume dependent weighting to account for
% different muscle sizes.
weightsType = 'volumeweighted'; 
% In the effort term, we want to use the squared neural excitation of the muscles.
exponent = 2; 
% Now we can add the objective term by specifiying the function handle 'effortTermMuscles'.
problem.addObjective(@effortTermMusclesAct, Weff, weightsType, exponent); 
% use effortTermMusclesAct instead of effortTermMuscles

% Additionally, we have arms in our 3D model which are actuated using
% torques. We use here the same weighting and the same exponent as above.
problem.addObjective(@effortTermTorques, Weff, exponent); 
problem.addObjective(@minFootBoardDistance,1);

%% Add constraint(s) to the problem
%problem.addConstraint(@dynamicConstraints,repmat(model.constraints.fmin,1,nNodes-1), repmat(model.constraints.fmax,1,nNodes-1))
problem.addConstraint(@equilibriumConstraints, model.constraints.fmin, model.constraints.fmax); 
problem.addConstraint(@equilibriumConstraintsSurf, zeros(1,(nNodes)*6)',zeros(1,(nNodes)*6)');

%problem.addConstraint(@dynamicConstraintsSurf,repmat(1,1,(nNodes-1)*6),repmat(1,1,(nNodes-1)*6))
%.addConstraint(@dynamicConstraintsSurf,zeros(1,(nNodes-1)*6),zeros(1,(nNodes-1)*6))

Ncontactpoints = model.nCPs;
NcontactConstraints = 3*Ncontactpoints;

%problem.addConstraint(@weldJointSurfboardConstraint, -1e-2*ones(1,12), 1e-2*ones(1,12))%1e-3*ones(1,10))
%problem.addConstraint(@maintainFootOnPlane, zeros(1,3*1),zeros(1,3*1), model.surfboard.curRearFoot)  % maybe not necessary, foot should move minimal into the board for penetration

cBoardMin = zeros(1,NcontactConstraints*nNodes);
cBoardMax = zeros(1,NcontactConstraints*nNodes);
problem.addConstraint(@contactSurfboardConstraintNEW, cBoardMin, cBoardMax)

%problem.addConstraint(@maintainRelFootDistance, zeros(10,1),zeros(10,1), 1)  % -> not used! TODO: adapt R_calc front if using


end
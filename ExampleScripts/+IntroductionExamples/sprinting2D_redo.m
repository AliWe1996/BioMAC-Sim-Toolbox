%======================================================================
%> @file Sprinting/sprinting2D_redo.m
%> @brief Function to specify the optimization problem for 2D sprint
%running
%>
%> @author Christopher Loeffelmann
%> @date May, 2021
%======================================================================

% ======================================================================
%> @brief Function to specify the optimization problem for 2D sprint running
%>
%> @param   model          Gait2dc: Model which should be used for the simulation
%> @param   resultfile     String: Name of the resultfile including path
%> @param   trackingData   TrackingData: Tracking Data containing angles and GRFs data 
%> @param   effortWeight   Double: Weight for effortTermMuscles.m
%>                         necessary for investigation of optimal effort weighting
%> @param   isSymmetric    Bool: Specifys weather we assume symmetry of the
%>                         movement. If we assume symmetry, we simulate only one half 
%>                         of gait cycle. This has to fit to the tracking data.
%> @param   initialGuess   String: Filename with path specifying the initial guess 
%> @param   Weffort        Double: effort weighting
%> @param   exp            Int: Exponent for muscle effort objective
%> @retval  problem        Collocation: Optimization problem for 2D running
% ======================================================================
function problem = sprinting2D_redo(model, resultfile, isSymmetric, initialGuess, Weffort, exp)
%% Fixed settings
% We can choose the number of collocation nodes.
nNodes = 50;   
% Most of the time we use backard euler for discretization which is encoded with 'BE'.
Euler = 'BE';
% We usually use the name of the resultfile for the name of the logfile
logfile = resultfile;
% We want to plot intermediate results during solving of the problem.
plotLog = 1;

%% Create collocation problem
problem = Collocation(model, nNodes, Euler, logfile, plotLog);
%% Add states and controls including their bounds and initial values to the problem
% Get upper and lower bounds of the model and resize it
xmin = repmat(model.states.xmin, 1, nNodes+1); % ask Eva when we use +1
xmax = repmat(model.states.xmax, 1, nNodes+1);

% Adapt the bounds for the first node to start the movement at X = 0
xmax(model.extractState('q', 'pelvis_tx'), 1) = 0;
xmin(model.extractState('q', 'pelvis_tx'), 1) = 0; 

xmax(model.extractState('a'), :) = 2.*xmax(model.extractState('a'), :);
%xmin(model.extractState('a', :), :) = 0; 


% Add states (initial values will be specified later)
problem.addOptimVar('states', xmin, xmax);

%Add controls
controls_upper_boundary = zeros(16, 1);
controls_upper_boundary(:) = 1;
problem.addOptimVar('controls',repmat(model.controls.xmin,1,nNodes+1), repmat(controls_upper_boundary,1,nNodes+1));

% Add duration of the movement 
problem.addOptimVar('dur', 0.05, 0.5);


% Add speed in x direction of the movement. 
problem.addOptimVar('speed', 6, 100); 

% After adding all the components to X, we can use a previous solution
% as  initial guess. In this case, we use the standing solution we produced
% before.
problem.makeinitialguess(initialGuess); 

%% Add objective terms to the problem
%Speed term, which is supposed to get maximized
Wspeed = 10;
problem.addObjective(@maximizeSpeed, Wspeed);

% Add the effort term 
effortType = 'equal'; %'volumeWeight'
effortExponent = exp;
problem.addObjective(@effortTermMusclesAct, Weffort, effortType, effortExponent); 

% Regulatization term. This ensures smooth
% movements and helps the solver to converge more easily. 
Wreg = 0.001;
problem.addObjective(@regTerm, Wreg);

%% Add constraints to the problem
% Similar to the standing simulation, we have to ensure that the dynamic
% constraints of the model are fullfiled. 
problem.addConstraint(@dynamicConstraints,repmat(model.constraints.fmin,1,nNodes),repmat(model.constraints.fmax,1,nNodes))

% Furthermore, we now that a gait cycle is a period movement. We use this
% knowledge to limit the possible soluations.
problem.addConstraint(@periodicityConstraint,zeros(model.nStates+model.nControls,1),zeros(model.nStates+model.nControls,1),isSymmetric)

end


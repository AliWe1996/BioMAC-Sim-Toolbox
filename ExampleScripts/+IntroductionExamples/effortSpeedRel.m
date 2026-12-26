%==========================================================================
%> @file Sprinting/effortSpeedRel.m
%> @date July, 2021
%> @author Christopher Loeffelmann
%> @brief Function to perform sprinting simulations for effort speed
%> relationship
%> @param path2repo   String:  Path to repository
%> @param dateString  String:  Date String
%> @param coll        Gait2dc: List of multiple 2d models
%> @param height      Double:  List of model heights
%> @param modelNr     String:  Number of the current model
%> @param exponent    Int:     Exponent for muscular effort objective
%> @param Weffort     Double:  List of all effort weightings
%==========================================================================
function output = effortSpeedRel(path2repo, dateString, coll, height, modelNr, exponent,  Weffort)
output=1;
for h = 1:numel(height)
    
    heightStr = [num2str(height{h}), ' m'];
    heightStr = strrep(heightStr, '.', '_');
    mod_h = coll{h};
    model = mod_h.getRandomParticipant(10);
    
    % Get date
    resultFolder = ['results/SprintSim/EffortSpeedRelationship/', dateString, '/Exponent_', int2str(exponent), filesep,'InitGuess_' modelNr, filesep, heightStr];
    resultFileStanding = [path2repo,filesep,resultFolder,filesep, mfilename,'_standing'];
    
    % Create resultfolder if it does not exist
    if ~exist([path2repo,filesep,resultFolder], 'dir')
        mkdir([path2repo,filesep,resultFolder]);
    end
    currentWInd = 1;
    
    while 1
        if currentWInd == 1
            for i = 1:5
                % Call IntroductionExamples.standing2D() to specify the optimizaton problem
                % => Have a look into it ;)
                problemStanding = IntroductionExamples.standing2D(model, resultFileStanding);
                
                % Create an object of class solver. We use most of the time the IPOPT here.
                solver = IPOPT();
                
                % Change settings of the solver
                solver.setOptionField('tol', 0.0000001);
                solver.setOptionField('constr_viol_tol', 0.000001);
                
                % Solve the optimization problem
                resultStanding = solver.solve(problemStanding);
                
                
                %Variable to lowest Objective Value calculated
                
                objTerm = resultStanding.problem.objectiveTerms.weightedValueHist;
                newObjectiveValue = objTerm(end);
                
                
                %Check if objective is lower than smallest previous value
                if i == 1 ||newObjectiveValue < smallestObjectiveValue
                    % Save the result
                    resultStanding.save(resultFileStanding);
                    
                    % Redefine Objective value and store current result in validResult
                    smallestObjectiveValue = newObjectiveValue;
                    validResult = resultStanding;
                    
                    % To plot the result we have to extract the states x from the result vector X
                    x = resultStanding.X(resultStanding.problem.idx.states);
                end
                
            end
        end
        initialGuess = resultFileStanding;
        
        
        % Initial guess is result with lowest objective
        
        %     % Now, we can plot the stick figure visualizing the result
        %     figure();
        %     validResult.problem.model.showStick(x);
        %     title('2D Standing');
        %
        %% Running at maximum speed
        effortStr = strrep(num2str(Weffort{currentWInd}), '.', '_');
        
        if currentWInd == 1
            resultFolder   = ['results/SprintSim/EffortSpeedRelationship/', dateString, '/Exponent_', int2str(exponent) , '/Effort_0', '/Model_', heightStr, '_Nr_', modelNr]; % Relative from the path of the repository
            resultFileSprinting  = [path2repo,filesep,resultFolder,filesep, 'EffortSpeedRelHStrengt_Effort_0_Model_', heightStr, '_Nr_', modelNr];
        else
            resultFolder   = ['results/SprintSim/EffortSpeedRelationship/', dateString, '/Exponent_', int2str(exponent) , '/Effort_', effortStr, '/Model_', heightStr, '_Nr_', modelNr]; % Relative from the path of the repository
            resultFileSprinting  = [path2repo,filesep,resultFolder,filesep, 'EffortSpeedRelHStrengt_Effort_', effortStr, '_Model_', heightStr, '_Nr_', modelNr];
            
        end
        
        
        
        % Create resultfolder if it does not exist
        if ~exist([path2repo,filesep,resultFolder], 'dir')
            mkdir([path2repo,filesep,resultFolder]);
        end
        
        effort = Weffort{currentWInd};
        
        %Adjusted the value according to Samozino(2016): used size and
        %weight of model to calculate
        model.drag_coefficient = 0.268841;
        
        % => You may have noticed that the mex file was again initialized after
        % changing the air drag. This is necessary to update the model parameters
        % of the mex file.
        
        % Call IntroductionExamples.sprinting2D() to specify the optimizaton problem
        % => Have a look into it ;)
        isSymmetric = 1;
        
        problemSprinting = IntroductionExamples.sprinting2D_redo(model, resultFileSprinting, isSymmetric, initialGuess, effort, exponent);
        
        
        % Create solver and change solver settings
        % original tol: 0.0005
        solver = IPOPT();
        solver.setOptionField('max_iter', 5000);
        solver.setOptionField('tol', 0.001);
        
        resultSprinting = solver.solve(problemSprinting);
        if resultSprinting.converged == 1
            % Solve the optimization problem and save the result
            
            resultSprinting.save(resultFileSprinting);
            
            %resultSprinting.problem.writeMovie(resultSprinting.X, resultSprinting.filename, [], [], {1, 0, 1}, 1);
            currentWInd = currentWInd + 1;
            close all
            
            
        else
            
            currentWInd = 1;
            close all
            
        end
        
        
        close all
        clc
        
        
        if currentWInd == numel(Weffort) + 1
            break;
        end
        
        
    end
end
end

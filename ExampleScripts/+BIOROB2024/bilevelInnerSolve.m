%======================================================================
%> @file bilevelInnerSolve.m
%> @brief Inner-loop cost function for the bilevel optimisation.
%>
%> @details
%> Builds the exoskeleton model from the Bezier parameters, solves the
%> optimal control problem with IPOPT, and returns the metabolic cost.
%> A 1e6 sentinel is returned if the solve does not converge.
%>
%> IPOPT output is captured with diary so the iteration table still prints
%> live while the exit status is parsed.
%>
%> Exit modes:
%>   - Optimal Solution Found     -> converged=1, mode=optimal
%>   - Solved To Acceptable Level -> converged=1, mode=acceptable
%>   - Maximum Number of Iters    -> converged=0, mode=max_iter
%>   - Jacobian callback error    -> converged=0, mode=ipopt_callback_error
%>   - Infeasible / Restoration   -> converged=0, mode=infeasible/restoration_failed
%======================================================================

function metCost = bilevelInnerSolve(x, ...
    resultWalking, modelFile, trackingData, ...
    targetSpeed, targetDuration, isSymmetric, ...
    resultFileWalking, resultFileExoBase, ...
    logFile, samplesFolder, ...
    exoMass_shank, exoMass_foot, ...
    sampleTag)


    trackingData = TrackingData.loadStruct(trackingData);



    % ── Parse decision variables ──────────────────────────────────────────
    skew      = [x(1), x(2)];
    concavity = [x(3), x(4)];

    bodyweight = trackingData.participantMass;
    bodyheight = trackingData.participantHeight;

    [startAngle, endAngle] = BIOROB2024.findStartEndAngles( ...
        resultWalking.problem, resultWalking.X);

    minActuatedTorque = 0.5;
    peakTorque        = 0.75 * bodyweight;

    % ── Build exo model and re-apply extra mass ──────────────────────────
    model_exo = Gait2dc_HumoAnkle( ...
        startAngle, endAngle, minActuatedTorque, peakTorque, ...
        skew, concavity, modelFile, bodyheight, bodyweight);
    gait2dc('Set', 'Extra Mass', [2, exoMass_shank, 0, 0]);
    gait2dc('Set', 'Extra Mass', [3, exoMass_foot,  0, 0]);

    expectedMass = bodyweight + 2*exoMass_shank + 2*exoMass_foot;
    actualMass   = gait2dc('Get', 'Total Mass');
    fprintf('  [%s] mass check: %.2f kg (expected %.2f)\n', ...
            sampleTag, actualMass, expectedMass);
    if abs(actualMass - expectedMass) > 0.01
        error('bilevelInnerSolve:MassMismatch', ...
              'Mass not properly applied for sample %s! Expected %.2f, got %.2f', ...
              sampleTag, expectedMass, actualMass);
    end

    % ── Build the inner-loop problem ──────────────────────────────────────
    Wtrack = 1;
    isExo  = 1;
    problemExo = BIOROB2024.walking2D_fixedsteprate( ...
        model_exo, Wtrack, resultFileExoBase, trackingData, ...
        targetSpeed, targetDuration, isSymmetric, ...
        resultFileWalking, isExo);

    solver = IPOPT();
    solver.setOptionField('max_iter', 10000); 


    global BIOROB_NAN_COUNT
    if isempty(BIOROB_NAN_COUNT), BIOROB_NAN_COUNT = 0; end
    nanCountBefore = BIOROB_NAN_COUNT;

    % ── Solve with diary capture (LIVE output preserved) ─────────────────
    % diary writes to a file while also printing to the command window,
   
    diaryFile = [tempname '.iplog'];

    % Save and disable any pre-existing diary so our capture is clean
    prevDiaryFile  = get(0, 'DiaryFile');
    prevDiaryState = strcmp(get(0, 'Diary'), 'on');
    if prevDiaryState, diary off; end

    converged = false;
    metCost   = 1e6;
    failMode  = 'unset';
    result    = [];
    matlabException = false;

    diary(diaryFile);
    diary on;
    try
        result = solver.solve(problemExo);
    catch ME
        diary off;
        fprintf('  [bilevelInnerSolve] MATLAB exception: %s\n', ME.message);
        matlabException = true;
        failMode = 'matlab_exception';
    end
    diary off;

    % Restore previous diary if it was active
    if prevDiaryState
        diary(prevDiaryFile);
        diary on;
    end

    % Read what was captured
    solverOutput = '';
    if exist(diaryFile, 'file')
        fid = fopen(diaryFile, 'r');
        if fid > 0
            solverOutput = fread(fid, '*char')';
            fclose(fid);
        end
        try, delete(diaryFile); catch, end
    end



    % Parse number of iterations from IPOPT summary
    iterMatch = regexp(solverOutput, 'Number of Iterations\.+:\s*(\d+)', 'tokens');
    if ~isempty(iterMatch)
        nIter = str2double(iterMatch{1}{1});
    else
        nIter = -1;
    end




    % ── Parse IPOPT exit status ───────────────────────────────────────
    if ~matlabException
        foundOptimal    = contains(solverOutput, 'Optimal Solution Found');
        foundAcceptable = contains(solverOutput, 'Solved To Acceptable Level');
        hitMaxIter      = contains(solverOutput, 'Maximum Number of Iterations Exceeded');
        ipoptCBError    = contains(solverOutput, 'error when executing the Jacobian callback') || ...
                          contains(solverOutput, 'IpoptException') || ...
                          contains(solverOutput, 'Error using Ipopt Matlab interface');
        infeasible      = contains(solverOutput, 'Infeasible Problem Detected') || ...
                          contains(solverOutput, 'Converged to a point of local infeasibility');
        restoreFail     = contains(solverOutput, 'Restoration Failed');

        if ipoptCBError
            failMode = 'ipopt_callback_error';
        elseif hitMaxIter
            failMode = 'max_iter';
        elseif infeasible
            failMode = 'infeasible';
        elseif restoreFail
            failMode = 'restoration_failed';
        elseif foundOptimal || foundAcceptable
            try
                rawCost = result.problem.getMetabolicCost(result.X);
                rawCost = real(rawCost);
                if isnan(rawCost) || isinf(rawCost) || rawCost <= 0
                    failMode = 'invalid_cost';
                else
                    metCost   = rawCost;
                    converged = true;
                    if foundOptimal
                        failMode = 'optimal';
                    else
                        failMode = 'acceptable';
                    end
                end
            catch costME
                fprintf('  [%s] cost evaluation threw: %s\n', sampleTag, costME.message);
                failMode = 'cost_eval_error';
            end
        else
            failMode = 'unknown_exit';
        end

        % Save sample regardless of outcome (helpful for diagnosis)
        if ~isempty(result)
            sampleFile = fullfile(samplesFolder, ['sample_' sampleTag]);
            try
                result.save(sampleFile);
            catch saveME
                fprintf('  [%s] save failed: %s\n', sampleTag, saveME.message);
            end
        end
    end

    nanCountThisSample = BIOROB_NAN_COUNT - nanCountBefore;
    fprintf('  [%s] metCost = %.4f, converged = %d, NaN = %d, mode = %s\n', ...
            sampleTag, metCost, converged, nanCountThisSample, failMode);

    appendLogRow(logFile, sampleTag, x, metCost, converged, ...
                 nanCountThisSample, failMode, nIter);
end


function appendLogRow(logFile, sampleTag, x, metCost, converged, nanCount, failMode, nIter)
    if ~exist(logFile, 'file')
        fid = fopen(logFile, 'w');
        fprintf(fid, ['timestamp;sampleTag;skewDorsi;skewPlantar;', ...
                      'concDorsi;concPlantar;metCost;converged;', ...
                      'nanCount;nIter;failMode\n']);
        fclose(fid);
    end
    fid = fopen(logFile, 'a');
    fprintf(fid, '%s;%s;%.6f;%.6f;%.6f;%.6f;%.6f;%d;%d;%d;%s\n', ...
            char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')), ...
            sampleTag, x(1), x(2), x(3), x(4), metCost, converged, ...
            nanCount,nIter, failMode);
    fclose(fid);
end
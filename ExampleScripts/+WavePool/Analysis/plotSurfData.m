%======================================================================
%> @file +WavePool/Analysis/plotSurfData.m
%> @brief Main WavePool analysis/plotting script: loads simulation results,
%>        compares them against pose-estimation and surfboard sensor data,
%>        and generates summary tables and figures (angles, moments, forces,
%>        activations, Bland-Altman, SPM, peak boxplots)
%>
%> @author Alexander Weiss
%> @date May, 2026
%======================================================================
clearvars;
close all;
clc;

% ---- Top-level switches: set to 1 to enable each analysis/plot stage ----
plotAngles = 0;        % plot joint angle curves
plotMoments = 0;       % plot joint moment curves
plotForces = 0;        % plot ground-reaction / board contact force curves
plotAct = 0;           % plot muscle activation curves
doTableSummary = 0;    % write biomechanics summary tables
doBlandAltmann = 0;    % run pose-vs-sim Bland-Altman agreement analysis
doFlowSPM = 0;         % run continuous (SPM) model-vs-sensor force comparison
doPeakBP = 1;          % generate peak activation/moment boxplots

doPresentation = 0;    % use compact presentation-style figure layout/fonts


scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(fileparts(scriptDir)));
srcDir = fullfile(repoRoot, 'src');
if exist(fullfile(srcDir, 'result', '@Result', 'Result.m'), 'file') ~= 2
    error('plotData:MissingSrcPath', 'Could not locate the toolbox src directory at %s.', srcDir);
end
addpath(genpath(srcDir));

path2repo = fullfile(repoRoot, 'results', 'WavePool_Study', 'FinalFinalRes');

poseOmission = struct();
poseOmission.exact = {
    % 'hip_rotation_r'
    % 'knee_angle_l'
    };
poseOmission.contains = { %
    'pelvis', ...
    'elbow',...
    'arm',    
    };

participantMetadata = table( ...
    ["participant_01"; "participant_02"; "participant_03"], ...
    ["frontside"; "backside"; "frontside"], ...
    ["regular"; "regular"; "goofy"], ...
    'VariableNames', {'participantId', 'turnDirection', 'stance'});

trialTrimConfig = struct();
trialTrimConfig.startSamples = 10;
trialTrimConfig.endSamples = 10;

muscleFmaxMap = createMuscleFmaxMap();

flowConfig = struct();
flowConfig.searchRoots = {path2repo, fullfile(path2repo, 'surfboardData')};
flowConfig.signalColumn = 8;
flowConfig.signalScale = 1;
flowConfig.maxLagFraction = 0.25;
flowConfig.normalizedSamples = 101;
flowConfig.significanceAlpha = 0.05;
% Threshold shown in Fig. 6: "fdr" (Benjamini-Hochberg, the decision used in the
% analysis), "rft" (random field theory, spm1d), "bonferroni" or "all".
flowConfig.fig6Threshold = "fdr";
% spm1d (random-field-theory threshold in Fig. 6): https://github.com/0todd0000/spm1dmatlab
flowConfig.spm1dPath = fullfile(getenv('HOME'), 'Documents', 'MATLAB', 'spm1dmatlab');
flowConfig.trimConfig = trialTrimConfig;

primaryAngleNames = { ...
    'hip_flexion_r', 'hip_adduction_r', 'hip_rotation_r', ...
    'knee_angle_r', 'ankle_angle_r', ...
    'hip_flexion_l', 'hip_adduction_l', 'hip_rotation_l', ...
    'knee_angle_l', 'ankle_angle_l'};

if doPresentation == 1
    primaryAngleNames = {
    'hip_flexion_r',  ...
    'hip_flexion_l' };

    % primaryAngleNames = {
    % 'knee_angle_r',  ...
    % 'knee_angle_l' };
end


participantGroups = getParticipantGroups(path2repo);
if isempty(participantGroups)
    error('plotData:NoResultFiles', 'No participant result files were found in %s.', path2repo);
end

firstResult = loadResultFile(participantGroups(1).files{1});
settings = createPlotSettings(firstResult);
templateTable = firstResult.problem.extractData(firstResult.X, settings);

plotTable = templateTable(:, {'type', 'name', 'unit'});
plotTable = convertActivationUnitsInPlotTable(plotTable, muscleFmaxMap);

participantSeries = repmat(createEmptyParticipantSeries(height(plotTable)), numel(participantGroups), 1);
% Summarize each participant's simulation files into consistent mean/trial sets.
for iParticipant = 1:numel(participantGroups)
    participantSeries(iParticipant) = summarizeParticipantGroup(participantGroups(iParticipant), settings, plotTable, trialTrimConfig, muscleFmaxMap);
end

peDataRoot = fullfile(path2repo, 'PE_Data');
% Load and align the pose-estimation trials before comparing them to simulation.
for iParticipant = 1:numel(participantGroups)
    participantSeries(iParticipant) = loadPEDataIntoSeries( ...
        participantSeries(iParticipant), ...
        participantGroups(iParticipant), ...
        plotTable, ...
        peDataRoot, ...
        0.25, ...
        trialTrimConfig);
end

[participantSeries, omittedPoseNames] = omitPoseSignals(plotTable, participantSeries, poseOmission);
if ~isempty(omittedPoseNames)
    fprintf('Omitting pose-estimation traces for: %s\n', strjoin(omittedPoseNames, ', '));
end

rowMaskTransAngle = strcmp(plotTable.type, 'translation') | strcmp(plotTable.type, 'angle');
comparisonPlotTable = plotTable(rowMaskTransAngle, :);
comparisonSeries = subsetParticipantSeries(participantSeries, rowMaskTransAngle);
% Front/rear-leg (stance-dependent) versions of the bilateral signals, used for
% all figures: regular stance -> front = left leg, goofy stance -> front = right leg
[comparisonPlotTableLeg, comparisonSeriesLeg] = remapSeriesToFrontRear( ...
    comparisonPlotTable, comparisonSeries, participantMetadata);
rowMaskAngle = strcmp(plotTable.type, 'angle');
anglePlotTable = plotTable(rowMaskAngle, :);
angleSeries = subsetParticipantSeries(participantSeries, rowMaskAngle);
rowMaskMoment = strcmp(plotTable.type, 'moment');
momentPlotTable = plotTable(rowMaskMoment, :);
momentSeries = subsetParticipantSeries(participantSeries, rowMaskMoment);

% Derive the agreement statistics and the Bland-Altman source samples from
% the same aligned simulation-vs-pose curve pairs.
metricsTable = computePoseComparisonMetrics(comparisonPlotTable, comparisonSeries);
metricsTable = annotatePrimaryLowerLimbMetrics(metricsTable, primaryAngleNames);
summaryTable = summarizePoseComparisonMetrics(metricsTable);
primaryLowerLimbSummaryTable = summarizePoseComparisonMetrics(metricsTable(metricsTable.isPrimaryLowerLimb, :));
poseAgreementSampleTable = collectPoseAgreementSamples(comparisonPlotTableLeg, comparisonSeriesLeg);   % front/rear leg
metricsTableLeg = computePoseComparisonMetrics(comparisonPlotTableLeg, comparisonSeriesLeg);

metricsFile = fullfile(scriptDir, 'PoseVsInertialMetrics.csv');
summaryFile = fullfile(scriptDir, 'PoseVsInertialMetricsSummary.csv');
primaryLowerLimbSummaryFile = fullfile(scriptDir, 'PoseVsInertialPrimaryLowerLimbSummary.csv');
writetable(metricsTable, metricsFile);
writetable(summaryTable, summaryFile);
writetable(primaryLowerLimbSummaryTable, primaryLowerLimbSummaryFile);
writetable(metricsTableLeg, fullfile(scriptDir, 'PoseVsInertialMetrics_FrontRear.csv'));

fprintf('\nPose estimation vs inertial summary:\n');
disp(summaryTable);
fprintf('Detailed metrics written to %s\n', metricsFile);
fprintf('Summary metrics written to %s\n', summaryFile);
fprintf('Primary lower-limb summary written to %s\n', primaryLowerLimbSummaryFile);
if doBlandAltmann == 1
    plotPoseBlandAltmanSummary(poseAgreementSampleTable, scriptDir, 'PoseVsInertialBlandAltman');
end
% Compare the modeled force waveforms against the surfboard flow proxy, then
% summarize both file-level and continuous phase statistics.
kineticPerFileTable = computeKineticComparisonPerFile(participantGroups, participantMetadata, flowConfig);
kineticSummaryTable = summarizeKineticComparison(kineticPerFileTable);
kineticWaveformPairs = collectNormalizedKineticWaveformPairs(participantGroups, participantMetadata, flowConfig);
[kineticContinuousSummaryTable, kineticContinuousPhaseTable] = computeKineticContinuousComparison(kineticWaveformPairs, flowConfig);
biomechanicsParticipantTable = computeBiomechanicsParticipantMetrics( ...
    anglePlotTable, angleSeries, momentPlotTable, momentSeries, participantGroups, participantMetadata, primaryAngleNames, kineticSummaryTable);
biomechanicsGroupTable = compareTurnDirections(biomechanicsParticipantTable);

kineticPerFileFile = fullfile(scriptDir, 'KineticFlowComparisonPerFile.csv');
kineticSummaryFile = fullfile(scriptDir, 'KineticFlowComparisonSummary.csv');
kineticContinuousSummaryFile = fullfile(scriptDir, 'KineticFlowContinuousComparisonSummary.csv');
kineticContinuousPhaseFile = fullfile(scriptDir, 'KineticFlowContinuousComparisonPhases.csv');
biomechanicsParticipantFile = fullfile(scriptDir, 'BottomTurnBiomechanicsPerParticipant.csv');
biomechanicsGroupFile = fullfile(scriptDir, 'BottomTurnFrontsideBacksideComparison.csv');
writetable(kineticPerFileTable, kineticPerFileFile);
writetable(kineticSummaryTable, kineticSummaryFile);
writetable(kineticContinuousSummaryTable, kineticContinuousSummaryFile);
writetable(kineticContinuousPhaseTable, kineticContinuousPhaseFile);
writetable(biomechanicsParticipantTable, biomechanicsParticipantFile);
writetable(biomechanicsGroupTable, biomechanicsGroupFile);

fprintf('\nKinetic flow comparison summary:\n');
disp(kineticSummaryTable);
fprintf('Per-file kinetic metrics written to %s\n', kineticPerFileFile);
fprintf('Kinetic summary written to %s\n', kineticSummaryFile);
fprintf('Continuous kinetic summary written to %s\n', kineticContinuousSummaryFile);
fprintf('Continuous kinetic phases written to %s\n', kineticContinuousPhaseFile);

if doFlowSPM == 1
    plotForceFlowParameterMapping(kineticPerFileTable, scriptDir, 'ForceFlowParameterMapping');
    plotForceFlowContinuousSPM(kineticWaveformPairs, flowConfig, scriptDir, 'ForceFlowContinuousSPM', doPresentation);
end

% Reuse the same normalized flow summaries for the force overlays and the
% participant-level surfboard summary figures.
sensorSummarySeries = computeSurfboardSensorSeries(participantGroups, flowConfig);
rowMaskForce = strcmp(plotTable.type, 'GRF');
forceSeries = subsetParticipantSeries(participantSeries, rowMaskForce);
forcePlotTable = plotTable(rowMaskForce, :);
[verticalForcePlotTable, verticalForceSeries] = createVerticalForceSummary(forcePlotTable, forceSeries, sensorSummarySeries, kineticWaveformPairs);

if doPeakBP == 1
    % --- Peak activation & joint-moment analysis ----------------------------
    selectedMuscles = {'med_gas_r', 'med_gas_l', 'vas_lat_r', 'vas_lat_l', 'rect_fem_r', 'rect_fem_l', 'psoas_r', 'psoas_l'};%cl, 'soleus_r', 'soleus_l', 'bifemsh_r', 'bifemsh_l', 'vas_int_r', 'vas_int_l'};   % e.g. {'glut_max_r','vas_lat_r','soleus_r'}
    selectedJoints  = {'hip_flexion_r', 'knee_angle_r', 'ankle_angle_r', 'hip_flexion_l','knee_angle_l', 'ankle_angle_l'};   % e.g. {'hip_flexion_r','knee_angle_r','ankle_angle_r'}
    if doPresentation == 1        
        selectedJoints  = {'hip_flexion_r', 'hip_flexion_l', 'knee_angle_r', 'knee_angle_l'};   % e.g. {'hip_flexion_r','knee_angle_r','ankle_angle_r'}
        selectedMuscles = {'rect_fem_r', 'rect_fem_l', 'vas_lat_r', 'vas_lat_l'};%', 'soleus_r', 'soleus_l', 'bifemsh_r', 'bifemsh_l', 'vas_int_r', 'vas_int_l'};   % e.g. {'glut_max_r','vas_lat_r','soleus_r'}

        % selectedJoints  = {'knee_angle_r', 'knee_angle_l'};   % e.g. {'hip_flexion_r','knee_angle_r','ankle_angle_r'}
        % selectedMuscles = {'vas_lat_r', 'vas_lat_l'};%', 'soleus_r', 'soleus_l', 'bifemsh_r', 'bifemsh_l', 'vas_int_r', 'vas_int_l'};   % e.g. {'glut_max_r','vas_lat_r','soleus_r'}
    end

    % Descriptive, per-surfer analysis (Section 2.5.3): no inferential tests.
    % Per surfer: mean +/- SD and 95% CI of per-turn peaks. Between surfers:
    % Hedges' g with stratified bootstrap 95% CIs. The two frontside surfers
    % serve as the reference for inter-individual variability.
    peakCiLevel = 0.95;
    peakNBoot   = 5000;
    peakLegMapping = "frontRear";   % group by front/rear leg (stance-dependent); "anatomical" = left/right
    [peakTable, peakPairwiseTable, peakReferenceTable] = analyzePeakActivationsAndMoments( ...
        plotTable, participantSeries, peakCiLevel, selectedMuscles, selectedJoints, ...
        participantMetadata, peakNBoot, peakLegMapping);

    writetable(peakTable,          fullfile(scriptDir, 'PeakActivationsMoments.csv'));
    writetable(peakPairwiseTable,  fullfile(scriptDir, 'PeakActivationsMoments_PairwiseHedgesG.csv'));
    writetable(peakReferenceTable, fullfile(scriptDir, 'PeakActivationsMoments_ReferenceComparison.csv'));
    if doPresentation == 1
        plotPeakBoxplots(peakTable, scriptDir, 'PeakBoxplots_Pres', plotTable, participantSeries, doPresentation);
    else
        plotPeakBoxplots(peakTable, scriptDir, 'PeakBoxplots', plotTable, participantSeries);
    end
end

% Plot Flags
if plotAngles == 1
    % Front/rear-leg version (stance-dependent). The anatomical left/right
    % version can still be drawn with comparisonPlotTable / comparisonSeries.
    subPlotData(comparisonPlotTableLeg, ...
        comparisonSeriesLeg, ...
        'ResTransAngle_FrontRear', false, doPresentation);
    % subPlotData(comparisonPlotTable, ...
    %     comparisonSeries, ...
    %     'ResTransAngleAllTrials', ...
    %     true);
end

if plotForces == 1
    % subPlotDataWithFlowSensor(plotTable(rowMaskForce, :), ...
    %     forceSeries, ...
    %     sensorSummarySeries, ...
    %     'ResForcesWithFlow', ...
    %     sprintf('FFS column %d proxy', flowConfig.signalColumn));
    % subPlotDataWithFlowSensor(plotTable(rowMaskForce, :), ...
    %     forceSeries, ...
    %     sensorSummarySeries, ...
    %     'ResForcesWithFlowAllTrials', ...
    %     sprintf('FFS column %d proxy', flowConfig.signalColumn), ...
    %     true);
    % Front/rear foot (stance-dependent) plus summed vertical force
    [verticalForcePlotTableLeg, verticalForceSeriesLeg] = remapSeriesToFrontRear( ...
        verticalForcePlotTable, verticalForceSeries, participantMetadata);
    subPlotData(verticalForcePlotTableLeg, verticalForceSeriesLeg, 'ResForcesY_FrontRear', false, doPresentation);
    %subPlotData(verticalForcePlotTable, verticalForceSeries, 'ResForcesYAllTrials', true);
end

if plotMoments == 1
    [momentPlotTableLeg, momentSeriesLeg] = remapSeriesToFrontRear( ...
        momentPlotTable, momentSeries, participantMetadata);
    subPlotData(momentPlotTableLeg, ...
        momentSeriesLeg, ...
        'ResMoments_FrontRear');
end

if plotAct == 1
    % Continuous activation curves: the muscles of the peak analysis plus
    % the additional muscles below
    actCurveMuscles = [selectedMuscles, ...
        {'soleus_r', 'soleus_l', 'bifemsh_r', 'bifemsh_l', 'vas_int_r', 'vas_int_l'}];
    rowMaskActivation = strcmp(plotTable.type, 'a') & ...
        ismember(string(plotTable.name), string(actCurveMuscles(:)));
    [actPlotTableLeg, actSeriesLeg] = remapSeriesToFrontRear( ...
        plotTable(rowMaskActivation, :), ...
        subsetParticipantSeries(participantSeries, rowMaskActivation), ...
        participantMetadata);
    subPlotData(actPlotTableLeg, ...
        actSeriesLeg, ...
        'ResAct_FrontRear');
end

% Summary Tables
if doTableSummary == 1
    plotParticipantSensorSummary(sensorSummarySeries, 'velocityMean', 'velocityStd', ...
        'SurfboardVelocityComparison', 'Surfboard velocity', 'm/s', 'velocityTrials', false, true);
    plotParticipantSensorSummary(sensorSummarySeries, 'flowMean', 'flowStd', ...
        'SurfboardFlowProxyComparison', sprintf('FFS column %d proxy', flowConfig.signalColumn), 'a.u.', 'flowTrials', false, true);
    plotParticipantSensorSummary(sensorSummarySeries, 'velocityMean', 'velocityStd', ...
        'SurfboardVelocityComparisonAllTrials', 'Surfboard velocity', 'm/s', 'velocityTrials', true, true);
    plotParticipantSensorSummary(sensorSummarySeries, 'flowMean', 'flowStd', ...
        'SurfboardFlowProxyComparisonAllTrials', sprintf('FFS column %d proxy', flowConfig.signalColumn), 'a.u.', 'flowTrials', true, true);

    fprintf('\nBottom turn participant biomechanics:\n');
    disp(biomechanicsParticipantTable(:, 1:min(8, width(biomechanicsParticipantTable))));
    fprintf('Participant biomechanics written to %s\n', biomechanicsParticipantFile);
    fprintf('Frontside/backside comparison written to %s\n', biomechanicsGroupFile);
end



% Discovers participant/session/trial result files under path2repo and groups them by participant.
function participantGroups = getParticipantGroups(path2repo)
dirInfo = dir(fullfile(path2repo, 'participant_*'));
dirInfo = dirInfo([dirInfo.isdir]);

participantGroups = struct('name', {}, 'label', {}, 'files', {});
if isempty(dirInfo)
    return;
end

[~, sortIdx] = sort({dirInfo.name});
dirInfo = dirInfo(sortIdx);

for iDir = 1:numel(dirInfo)
    participantDir = fullfile(dirInfo(iDir).folder, dirInfo(iDir).name);
    fileInfo = dir(fullfile(participantDir, '*.mat'));
    fileInfo = fileInfo(~contains({fileInfo.name}, 'surfboard', 'IgnoreCase', true));
    if isempty(fileInfo)
        continue;
    end

    [~, fileSortIdx] = sort({fileInfo.name});
    fileInfo = fileInfo(fileSortIdx);
    filePaths = cellfun(@(name) fullfile(participantDir, name), {fileInfo.name}, 'UniformOutput', false);

    participantGroups(end + 1).name = dirInfo(iDir).name; %#ok<AGROW>
    participantGroups(end).label = formatParticipantLabel(dirInfo(iDir).name, numel(filePaths));
    participantGroups(end).files = filePaths;
end
end

% Formats a participant/session identifier into a display label string.
function label = formatParticipantLabel(groupName, ~)
    % Mapping from participant IDs to descriptive labels
    labelMap = struct( ...
        'participant_01', 'Regular Frontside', ...
        'participant_02', 'Regular Backside', ...
        'participant_03', 'Goofy Frontside', ...
        'participant_04', 'Goofy Backside' ...
    );

    % Normalize the groupName to a valid field name (replace hyphens etc.)
    fieldName = regexprep(groupName, '[^a-zA-Z0-9_]', '_');

    if isfield(labelMap, fieldName)
        label = labelMap.(fieldName);
    else
        % Fallback: clean up the name if not found in map
        label = strrep(groupName, '_', ' ');
    end

    % if nFiles > 1
    %     label = sprintf('%s (n=%d)', label, nFiles);
    % end
end

% function label = formatParticipantLabel(groupName, nFiles)
% 
% tokens = regexp(groupName, 'participant_(\d+)', 'tokens', 'once');
% if isempty(tokens)
%     label = strrep(groupName, '_', ' ');
% else
%     label = sprintf('Participant %s', tokens{1});
% end
% 
% % if nFiles > 1
% %     label = sprintf('%s (n=%d)', label, nFiles);
% % end
% end


% Loads a saved BioMAC Result object from disk.
function resultObj = loadResultFile(resultFile)
data = load(resultFile);
if ~isfield(data, 'result')
    error('plotData:MissingResult', 'File %s does not contain a ''result'' variable.', resultFile);
end
resultObj = data.result;
end


% Builds a settings struct (time vector, sample rate, etc.) derived from a Result object.
function settings = createPlotSettings(resultObj)
dofNames = resultObj.problem.model.dofs.Properties.RowNames;
idxTrans = ismember(dofNames, {'pelvis_tx', 'pelvis_ty', 'pelvis_tz'});

settings = struct();
settings.translation = dofNames(idxTrans);
settings.angle = dofNames(~idxTrans);
settings.a = resultObj.problem.model.muscles.Properties.RowNames;

settings.torque = dofNames(resultObj.problem.model.idxTorqueDof);
end


% Preallocates an empty participantSeries struct array with nRows signal slots.
function participantSeries = createEmptyParticipantSeries(nRows)
participantSeries = struct( ...
    'name', '', ...
    'label', '', ...
    'nFiles', 0, ...
    'simMean', {cell(nRows, 1)}, ...
    'simStd', {cell(nRows, 1)}, ...
    'simTrials', {cell(nRows, 1)}, ...
    'poseMean', {cell(nRows, 1)}, ...
    'poseStd', {cell(nRows, 1)}, ...
    'poseTrials', {cell(nRows, 1)});
end


% Aggregates all trials of one participant group into mean/std curves and per-trial curve sets for every signal in plotTable.
function participantSeries = summarizeParticipantGroup(group, settings, plotTable, trialTrimConfig, muscleFmaxMap)
nRows = height(plotTable);
participantSeries = createEmptyParticipantSeries(nRows);
participantSeries.name = group.name;
participantSeries.label = group.label;
participantSeries.nFiles = numel(group.files);

templateKeys = composeVariableKeysForMatching(plotTable);
simCurves = cell(nRows, 1);
poseCurves = cell(nRows, 1);

for iFile = 1:numel(group.files)
    resultObj = loadResultFile(group.files{iFile});
    currentTable = resultObj.problem.extractData(resultObj.X, settings);
    
    % Convert activation to CE Forces
    nNodesDur = resultObj.problem.nNodesDur+1;
    dur = resultObj.X(resultObj.problem.idx.dur);
    h = dur/(nNodesDur-1);

    %Test lower FMax
    resultObj.problem.model.muscles.fmax = resultObj.problem.model.muscles.fmax./2;
    resultObj.problem.model.muscles.lceopt = resultObj.problem.model.muscles.lceopt./1.2;

    states = resultObj.X(resultObj.problem.idx.states);
    statesd = (states(:, 2:nNodesDur) - states(:, 1:(nNodesDur-1))) / h;
    for i = 1:nNodesDur-1
        muscleCEForces(:,i) = resultObj.problem.model.getMuscleforces(states(:,i));%, statesd(:,i));
    end
    currentTable = convertActivationUnitsInPlotTable(currentTable, muscleFmaxMap);
    currentKeys = composeVariableKeysForMatching(currentTable(:, {'type', 'name', 'unit'}));
    [isMatch, currentIdx] = ismember(templateKeys, currentKeys);

    for iRow = 1:nRows
        if ~isMatch(iRow)
            continue;
        end

        idx = currentIdx(iRow);
        if idx > size(muscleCEForces,1)
            simCurve = transformSignalCurve(currentTable.sim{idx}, plotTable.type{iRow}, plotTable.name{iRow}, trialTrimConfig, muscleFmaxMap, muscleCEForces(idx-size(muscleCEForces,1),:));
        else
            simCurve = transformSignalCurve(currentTable.sim{idx}, plotTable.type{iRow}, plotTable.name{iRow}, trialTrimConfig, muscleFmaxMap, muscleCEForces);
        end
        simCurves{iRow} = appendCurve(simCurves{iRow}, simCurve);
        if ismember('mean', currentTable.Properties.VariableNames)
            poseCurve = transformSignalCurve(currentTable.mean{idx}, plotTable.type{iRow}, plotTable.name{iRow}, trialTrimConfig, muscleFmaxMap, muscleCEForces);
            poseCurves{iRow} = appendCurve(poseCurves{iRow}, poseCurve);
        end
    end
end

for iRow = 1:nRows
    [participantSeries.simMean{iRow}, participantSeries.simStd{iRow}] = summarizeCurveSet(simCurves{iRow});
    [participantSeries.poseMean{iRow}, participantSeries.poseStd{iRow}] = summarizeCurveSet(poseCurves{iRow});
    participantSeries.simTrials{iRow} = normalizeTrialSet(simCurves{iRow});
    participantSeries.poseTrials{iRow} = normalizeTrialSet(poseCurves{iRow});
end
end


% Appends a single trial curve to a curveSet cell array.
function curveSet = appendCurve(curveSet, curve)
if isempty(curve)
    return;
end

curve = curve(:);
if isempty(curveSet)
    curveSet = {curve};
else
    curveSet{end + 1} = curve;
end
end


% Computes the mean and std curve across all trials in a curveSet.
function [meanCurve, stdCurve] = summarizeCurveSet(curveSet)
meanCurve = [];
stdCurve = [];

if isempty(curveSet)
    return;
end

curveLengths = cellfun(@numel, curveSet);
targetLength = max(curveLengths);
xTarget = linspace(0, 1, targetLength);
curveMatrix = nan(targetLength, numel(curveSet));

for iCurve = 1:numel(curveSet)
    curve = curveSet{iCurve}(:);
    if numel(curve) == targetLength
        curveMatrix(:, iCurve) = curve;
    elseif isscalar(curve)
        curveMatrix(:, iCurve) = repmat(curve, targetLength, 1);
    else
        xCurve = linspace(0, 1, numel(curve));
        curveMatrix(:, iCurve) = interp1(xCurve, curve, xTarget, 'linear', 'extrap').';
    end
end

meanCurve = mean(curveMatrix, 2, 'omitnan');
if size(curveMatrix, 2) > 1
    stdCurve = std(curveMatrix, 0, 2, 'omitnan');
end
end


% Resamples every curve in curveSet onto a common normalized time base.
function normalizedCurveSet = normalizeTrialSet(curveSet)
if isempty(curveSet)
    normalizedCurveSet = {};
    return;
end

normalizedCurveSet = curveSet;
for iCurve = 1:numel(normalizedCurveSet)
    normalizedCurveSet{iCurve} = normalizedCurveSet{iCurve}(:);
end
end


% Applies trimming and signal-type-specific unit conversion (e.g. activation to force) to a raw curve.
function transformedCurve = transformSignalCurve(curve, signalType, signalName, trialTrimConfig, muscleFmaxMap, muscleCEForces)
transformedCurve = trimCurveSamples(curve, trialTrimConfig);
if size(muscleCEForces,1) == 1
    muscleCEForces = trimCurveSamples(muscleCEForces', trialTrimConfig);
end

if isempty(transformedCurve)
    return;
end

if strcmp(signalType, 'a')
    transformedCurve = convertActivationCurveToNewtons(signalName, transformedCurve, muscleFmaxMap, muscleCEForces);
end
end


% Removes the configured number of samples from the start/end of a curve.
function curve = trimCurveSamples(curve, trialTrimConfig)
if isempty(curve)
    return;
end

curve = curve(:);
if nargin < 2 || isempty(trialTrimConfig)
    return;
end

trimStart = getStructFieldOrDefault(trialTrimConfig, 'startSamples', 0);
trimEnd = getStructFieldOrDefault(trialTrimConfig, 'endSamples', 0);
trimStart = max(0, round(trimStart));
trimEnd = max(0, round(trimEnd));

if trimStart == 0 && trimEnd == 0
    return;
end

if numel(curve) <= (trimStart + trimEnd)
    warning('plotData:TrimSkipped', ...
        'Skipping trim for a curve with %d samples because start/end trim (%d/%d) would remove the full signal.', ...
        numel(curve), trimStart, trimEnd);
    return;
end

curve = curve((trimStart + 1):(numel(curve) - trimEnd));
end


% Returns inputStruct.(fieldName) if present, otherwise defaultValue.
function value = getStructFieldOrDefault(inputStruct, fieldName, defaultValue)
if isstruct(inputStruct) && isfield(inputStruct, fieldName)
    value = inputStruct.(fieldName);
else
    value = defaultValue;
end
end


% Converts a muscle activation curve to an estimated force curve (N) via Fmax scaling.
function convertedCurve = convertActivationCurveToNewtons(signalName, curve, muscleFmaxMap, muscleCEForces)
convertedCurve = curve(:);
if nargin < 3 || isempty(muscleFmaxMap)
    return;
end

muscleKey = matlab.lang.makeValidName(char(signalName));

% We try CE instead of Muscle Mapping here
%convertedCurve = muscleCEForces;

if isfield(muscleFmaxMap, muscleKey)
    convertedCurve = curve * muscleFmaxMap.(muscleKey);
end
% if isfield(muscleFmaxMap, muscleKey)
%     convertedCurve = convertedCurve * muscleFmaxMap.(muscleKey);
% end
end


% Updates plotTable unit labels for activation rows that were converted to force units.
function plotTable = convertActivationUnitsInPlotTable(plotTable, muscleFmaxMap)
if isempty(plotTable)
    return;
end

isActivation = strcmp(plotTable.type, 'a');
for iRow = find(isActivation).'
    muscleKey = matlab.lang.makeValidName(char(plotTable.name{iRow}));
    if isfield(muscleFmaxMap, muscleKey)
        plotTable.unit{iRow} = 'N';
    end
end
end


% Builds unique type|name keys for each row of plotTable.
function keys = composeVariableKeys(plotTable)
keys = strcat(plotTable.type, '|', plotTable.name, '|', plotTable.unit);
end


% Builds unique type|name keys for matching plotTable rows against another table.
function keys = composeVariableKeysForMatching(plotTable)
keys = strcat(string(plotTable.type), '|', string(plotTable.name));
end


% Returns a copy of participantSeries restricted to the signal rows selected by rowMask.
function subsetSeries = subsetParticipantSeries(participantSeries, rowMask)
subsetSeries = participantSeries;
fieldsToSubset = {'simMean', 'simStd', 'simTrials', 'poseMean', 'poseStd', 'poseTrials'};

for iParticipant = 1:numel(subsetSeries)
    for iField = 1:numel(fieldsToSubset)
        fieldName = fieldsToSubset{iField};
        subsetSeries(iParticipant).(fieldName) = subsetSeries(iParticipant).(fieldName)(rowMask);
    end
end
end


% =========================================================================
% PATCH: replace createVerticalForceSummary in plotData.m with this version
%
% Key changes vs. original:
%   1. The Fig8-pipeline branch is REMOVED for row 3.  Row 3 always uses the
%      raw (un-standardised) summed GRF_y so the y-axis is in BW (20-30 range).
%   2. The raw flow proxy (not the z-scored version) is peak-aligned to the
%      summed force before being stored as poseMean/poseTrials.
%   3. A new helper peakAlignCurve() is defined at the bottom.
% =========================================================================
 
% Combines ground-reaction-force components into a single vertical force summary series.
function [verticalForcePlotTable, verticalForceSeries] = createVerticalForceSummary(grfPlotTable, grfSeries, sensorSeries, waveformPairs)
 
rightMask = strcmp(grfPlotTable.name, 'GRF_y_r');
leftMask  = strcmp(grfPlotTable.name, 'GRF_y_l');
if ~any(rightMask) || ~any(leftMask)
    error('plotData:MissingVerticalForceSignals', ...
        'Could not locate GRF_y_r and GRF_y_l in the GRF plot table.');
end
rightIdx = find(rightMask, 1, 'first');
leftIdx  = find(leftMask,  1, 'first');
forceUnit = grfPlotTable.unit{rightIdx};
 
% Three rows: right foot, left foot, summed (raw BW)
verticalForcePlotTable = table( ...
    {'GRF'; 'GRF'; 'GRF'}, ...
    {'GRF_y_r'; 'GRF_y_l'; 'GRF_y_total'}, ...
    {forceUnit; forceUnit; forceUnit}, ...
    'VariableNames', {'type', 'name', 'unit'});
 
verticalForceSeries = repmat( ...
    createEmptyParticipantSeries(height(verticalForcePlotTable)), ...
    numel(grfSeries), 1);
 
for iParticipant = 1:numel(grfSeries)
    verticalForceSeries(iParticipant).name   = grfSeries(iParticipant).name;
    verticalForceSeries(iParticipant).label  = grfSeries(iParticipant).label;
    verticalForceSeries(iParticipant).nFiles = grfSeries(iParticipant).nFiles;
 
    % ── Row 1 : right GRF_y ──────────────────────────────────────────────
    verticalForceSeries(iParticipant).simMean{1}   = grfSeries(iParticipant).simMean{rightIdx};
    verticalForceSeries(iParticipant).simStd{1}    = grfSeries(iParticipant).simStd{rightIdx};
    verticalForceSeries(iParticipant).simTrials{1} = grfSeries(iParticipant).simTrials{rightIdx};
 
    % ── Row 2 : left GRF_y ───────────────────────────────────────────────
    verticalForceSeries(iParticipant).simMean{2}   = grfSeries(iParticipant).simMean{leftIdx};
    verticalForceSeries(iParticipant).simStd{2}    = grfSeries(iParticipant).simStd{leftIdx};
    verticalForceSeries(iParticipant).simTrials{2} = grfSeries(iParticipant).simTrials{leftIdx};
 
    % ── Row 3 : summed GRF_y (raw BW) ────────────────────────────────────
    % Always build from raw trial curves so units stay in BW (expected ~20-30).
    sumTrials = sumTrialCurveSets( ...
        grfSeries(iParticipant).simTrials{rightIdx}, ...
        grfSeries(iParticipant).simTrials{leftIdx});
    [sumMean, sumStd] = summarizeCurveSet(sumTrials);
    if isempty(sumMean)
        sumMean = sumMeanCurves( ...
            grfSeries(iParticipant).simMean{rightIdx}, ...
            grfSeries(iParticipant).simMean{leftIdx});
    end
    verticalForceSeries(iParticipant).simMean{3}   = sumMean;
    verticalForceSeries(iParticipant).simStd{3}    = sumStd;
    verticalForceSeries(iParticipant).simTrials{3} = sumTrials;
 
    % ── Row 3 overlay : raw flow proxy, peak-aligned to summed force ──────
    if nargin >= 3 && ~isempty(sensorSeries)
        matchIdx = find(strcmp({sensorSeries.name}, grfSeries(iParticipant).name), 1);
        if ~isempty(matchIdx)
            flowMean   = sensorSeries(matchIdx).flowMean;
            flowStd    = sensorSeries(matchIdx).flowStd;
            flowTrials = sensorSeries(matchIdx).flowTrials;
 
            if ~isempty(flowMean) && ~isempty(sumMean)
                targetN = numel(sumMean);
 
                % 1. Resample flow to match force length
                flowMeanR = resampleCurveToLength(flowMean(:), targetN);
                if ~isempty(flowStd)
                    flowStdR = resampleCurveToLength(flowStd(:), targetN);
                else
                    flowStdR = [];
                end
                for iTrial = 1:numel(flowTrials)
                    if ~isempty(flowTrials{iTrial})
                        flowTrials{iTrial} = resampleCurveToLength( ...
                            flowTrials{iTrial}(:), targetN);
                    end
                end
 
                % 2. Peak-align: shift flow so its peak lines up with the
                %    force peak (circular shift, no data lost)
                flowMeanR = peakAlignCurve(flowMeanR, sumMean);
                if ~isempty(flowStdR)
                    flowStdR = circshift(flowStdR, computePeakShift(flowMeanR, sumMean));
                end
                for iTrial = 1:numel(flowTrials)
                    if ~isempty(flowTrials{iTrial})
                        flowTrials{iTrial} = peakAlignCurve( ...
                            flowTrials{iTrial}, sumMean);
                    end
                end
 
                verticalForceSeries(iParticipant).poseMean{3}   = flowMeanR;
                verticalForceSeries(iParticipant).poseStd{3}    = flowStdR;
                verticalForceSeries(iParticipant).poseTrials{3} = flowTrials;
            end
        end
    end
end
end   % createVerticalForceSummary
 
 
% ── New helper: peak-align source to reference via circular shift ─────────
function aligned = peakAlignCurve(source, reference)
% Circularly shifts SOURCE so that its peak aligns with the peak of REFERENCE.
source    = source(:);
reference = reference(:);
if isempty(source) || isempty(reference)
    aligned = source;
    return;
end
[~, refPeak] = max(reference);
[~, srcPeak] = max(source);
lag    = refPeak - srcPeak;        % positive = shift source forward
aligned = circshift(source, lag);
end
 
% Computes the sample lag between the peaks of two curves.
function lag = computePeakShift(source, reference)
source    = source(:);
reference = reference(:);
[~, refPeak] = max(reference);
[~, srcPeak] = max(source);
lag = refPeak - srcPeak;
end

% Resamples curve to targetN points, capping input length at maxSamples.
function out = resampleCurve(curve, maxSamples, targetN)
    % Truncate then resample a curve to targetN points
    if isempty(curve)
        out = curve;
        return;
    end
    curve = curve(:);

    % Truncate at maxSamples if longer
    if numel(curve) > maxSamples
        curve = curve(1:maxSamples);
    end

    % Resample to targetN via linear interpolation
    xOld = linspace(0, 1, numel(curve));
    xNew = linspace(0, 1, targetN);
    out  = interp1(xOld, curve, xNew, 'linear')';
end


% Sums matching left/right trial curve sets sample-by-sample.
function sumTrials = sumTrialCurveSets(rightTrials, leftTrials)
sumTrials = {};
if isempty(rightTrials) || isempty(leftTrials)
    return;
end

nTrials = min(numel(rightTrials), numel(leftTrials));
sumTrials = cell(nTrials, 1);
for iTrial = 1:nTrials
    sumTrials{iTrial} = sumMeanCurves(rightTrials{iTrial}, leftTrials{iTrial});
end
end


% Sums two mean curves element-wise.
function summedCurve = sumMeanCurves(firstCurve, secondCurve)
summedCurve = [];
if isempty(firstCurve) || isempty(secondCurve)
    return;
end

targetLength = max(numel(firstCurve), numel(secondCurve));
firstCurve = resampleCurveToLength(firstCurve, targetLength);
secondCurve = resampleCurveToLength(secondCurve, targetLength);
summedCurve = firstCurve + secondCurve;
end


% Removes signal rows listed in poseOmission (exact or substring match) from plotTable/participantSeries.
function [participantSeries, omittedPoseNames] = omitPoseSignals(plotTable, participantSeries, poseOmission)
omitMask = getOmittedPoseMask(plotTable, poseOmission);
omittedPoseNames = plotTable.name(omitMask);

if ~any(omitMask)
    return;
end

omitIdx = find(omitMask);
for iParticipant = 1:numel(participantSeries)
    for iOmit = 1:numel(omitIdx)
        rowIdx = omitIdx(iOmit);
        participantSeries(iParticipant).poseMean{rowIdx} = [];
        participantSeries(iParticipant).poseStd{rowIdx} = [];
        participantSeries(iParticipant).poseTrials{rowIdx} = {};
    end
end
end


% Builds a logical mask of plotTable rows matching the poseOmission exact/contains lists.
function omitMask = getOmittedPoseMask(plotTable, poseOmission)
isAngle = strcmp(plotTable.type, 'angle');
signalNames = lower(string(plotTable.name));
omitMask = false(height(plotTable), 1);

if isfield(poseOmission, 'exact') && ~isempty(poseOmission.exact)
    exactNames = lower(string(poseOmission.exact));
    omitMask = omitMask | (isAngle & ismember(signalNames, exactNames));
end

if isfield(poseOmission, 'contains') && ~isempty(poseOmission.contains)
    for iPattern = 1:numel(poseOmission.contains)
        pattern = lower(string(poseOmission.contains{iPattern}));
        omitMask = omitMask | (isAngle & contains(signalNames, pattern));
    end
end
end


% Computes agreement metrics (RMSE, Pearson, etc.) between pose-based and simulated/IMU curves per signal/participant.
function metricsTable = computePoseComparisonMetrics(plotTable, participantSeries)
% Quantify agreement between the simulated and pose-derived mean curves.
maxRows = height(plotTable) * numel(participantSeries);
participant = strings(maxRows, 1);
type = strings(maxRows, 1);
name = strings(maxRows, 1);
unit = strings(maxRows, 1);
nFiles = nan(maxRows, 1);
nSamples = nan(maxRows, 1);
pearson = nan(maxRows, 1);
rmse = nan(maxRows, 1);
rRMSE = nan(maxRows, 1);
bias = nan(maxRows, 1);
diffStd = nan(maxRows, 1);
loaLower = nan(maxRows, 1);
loaUpper = nan(maxRows, 1);
proportionalBiasSlope = nan(maxRows, 1);
proportionalBiasPValue = nan(maxRows, 1);
rowCount = 0;
lumbarIdx = find(strcmp(plotTable.name, 'lumbar_extension'), 1);

for iParticipant = 1:numel(participantSeries)
    for iRow = 1:height(plotTable)
        simCurve = participantSeries(iParticipant).simMean{iRow};
        poseCurve = participantSeries(iParticipant).poseMean{iRow};
        if isempty(simCurve) || isempty(poseCurve)
            continue;
        end

        poseCurve = applyPoseCorrectionForComparison( ...
            plotTable, participantSeries(iParticipant), iRow, poseCurve, lumbarIdx);
        [simAligned, poseAligned] = alignCurvesForComparison(simCurve, poseCurve);

        rowCount = rowCount + 1;
        participant(rowCount) = string(participantSeries(iParticipant).label);
        type(rowCount) = string(plotTable.type{iRow});
        name(rowCount) = string(plotTable.name{iRow});
        unit(rowCount) = string(plotTable.unit{iRow});
        nFiles(rowCount) = participantSeries(iParticipant).nFiles;
        nSamples(rowCount) = numel(simAligned);
        rmse(rowCount) = calculateRMSE(simAligned, poseAligned);
        rRMSE(rowCount) = calculateRelativeRMSESafe(simAligned, poseAligned);
        bias(rowCount) = mean(simAligned - poseAligned, 'omitnan');
        diffStd(rowCount) = std(simAligned - poseAligned, 0, 'omitnan');
        loaLower(rowCount) = bias(rowCount) - 1.96 * diffStd(rowCount);
        loaUpper(rowCount) = bias(rowCount) + 1.96 * diffStd(rowCount);
        pearson(rowCount) = calculatePearsonSafe(simAligned, poseAligned);
        [proportionalBiasSlope(rowCount), proportionalBiasPValue(rowCount)] = calculateProportionalBiasSlope(simAligned, poseAligned);
    end
end

metricsTable = table( ...
    participant(1:rowCount), ...
    type(1:rowCount), ...
    name(1:rowCount), ...
    unit(1:rowCount), ...
    nFiles(1:rowCount), ...
    nSamples(1:rowCount), ...
    pearson(1:rowCount), ...
    rmse(1:rowCount), ...
    rRMSE(1:rowCount), ...
    bias(1:rowCount), ...
    diffStd(1:rowCount), ...
    loaLower(1:rowCount), ...
    loaUpper(1:rowCount), ...
    proportionalBiasSlope(1:rowCount), ...
    proportionalBiasPValue(1:rowCount), ...
    'VariableNames', {'participant', 'type', 'name', 'unit', 'nFiles', 'nSamples', 'Pearson', 'RMSE', 'rRMSE', 'Bias', 'DiffStd', 'LoALower', 'LoAUpper', 'ProportionalBiasSlope', 'ProportionalBiasPValue'});
end


% Gathers paired pose-vs-sim samples across all signals for Bland-Altman analysis.
function sampleTable = collectPoseAgreementSamples(plotTable, participantSeries)
% Assemble sample-wise Bland-Altman data from the aligned comparison curves.
participant = strings(0, 1);
signalGroup = strings(0, 1);
signalName = strings(0, 1);
unit = strings(0, 1);
samplePercent = zeros(0, 1);
methodMean = zeros(0, 1);
methodDifference = zeros(0, 1);
lumbarIdx = find(strcmp(plotTable.name, 'lumbar_extension'), 1);

for iParticipant = 1:numel(participantSeries)
    for iRow = 1:height(plotTable)
        simCurve = participantSeries(iParticipant).simMean{iRow};
        poseCurve = participantSeries(iParticipant).poseMean{iRow};
        if isempty(simCurve) || isempty(poseCurve)
            continue;
        end
        if ~strcmp(plotTable.type{iRow}, 'angle') || ~isHipOrKneeAngleName(plotTable.name{iRow})
            continue;
        end

        poseCurve = applyPoseCorrectionForComparison( ...
            plotTable, participantSeries(iParticipant), iRow, poseCurve, lumbarIdx);
        [simAligned, poseAligned] = alignCurvesForComparison(simCurve, poseCurve);
        if isempty(simAligned) || isempty(poseAligned)
            continue;
        end

        nSamples = numel(simAligned);
        participant(end + 1:end + nSamples, 1) = string(participantSeries(iParticipant).label); %#ok<AGROW>
        signalGroup(end + 1:end + nSamples, 1) = string(plotTable.type{iRow}); %#ok<AGROW>
        signalName(end + 1:end + nSamples, 1) = string(plotTable.name{iRow}); %#ok<AGROW>
        unit(end + 1:end + nSamples, 1) = string(plotTable.unit{iRow}); %#ok<AGROW>
        samplePercent(end + 1:end + nSamples, 1) = linspace(0, 100, nSamples).'; %#ok<AGROW>
        methodMean(end + 1:end + nSamples, 1) = 0.5 * (simAligned + poseAligned); %#ok<AGROW>
        methodDifference(end + 1:end + nSamples, 1) = simAligned - poseAligned; %#ok<AGROW>
    end
end

sampleTable = table(participant, signalGroup, signalName, unit, samplePercent, methodMean, methodDifference, ...
    'VariableNames', {'participant', 'signalGroup', 'signalName', 'unit', 'samplePercent', 'MethodMean', 'MethodDifference'});
end


% Applies a lumbar-reference correction to a pose curve before comparison.
function poseCurve = applyPoseCorrectionForComparison(plotTable, participantSeries, rowIdx, poseCurve, lumbarIdx)
% Ensure hip flexion pose signals are corrected with simulated lumbar extension
% before agreement metrics or Bland-Altman samples are assembled.
signalName = plotTable.name{rowIdx};
yLumbar = [];
if ~isempty(lumbarIdx)
    yLumbar = participantSeries.simMean{lumbarIdx};
end

poseCurve = adjustPoseCurveForComparison(signalName, poseCurve, yLumbar);
end


% True if signalName refers to a hip or knee angle.
function tf = isHipOrKneeAngleName(signalName)
signalName = lower(string(signalName));
tf = contains(signalName, 'hip_') || contains(signalName, 'knee_');
end


% Flags rows of metricsTable corresponding to the primary lower-limb angles of interest.
function metricsTable = annotatePrimaryLowerLimbMetrics(metricsTable, primaryAngleNames)
if isempty(metricsTable)
    metricsTable.isPrimaryLowerLimb = false(height(metricsTable), 1);
    return;
end

primaryAngleNames = string(primaryAngleNames(:));
metricsTable.isPrimaryLowerLimb = metricsTable.type == "angle" & ismember(metricsTable.name, primaryAngleNames);
end


% Aggregates per-trial pose comparison metrics into per-signal summary statistics.
function summaryTable = summarizePoseComparisonMetrics(metricsTable)
% Summarize pose-agreement statistics by participant and signal family.
if isempty(metricsTable)
    summaryTable = table();
    return;
end

participants = unique(metricsTable.participant, 'stable');
groupKeys = unique(strcat(metricsTable.type, "|", metricsTable.unit), 'stable');
maxRows = numel(participants) * numel(groupKeys);
participant = strings(maxRows, 1);
signalGroup = strings(maxRows, 1);
unit = strings(maxRows, 1);
nSignals = nan(maxRows, 1);
pearsonMean = nan(maxRows, 1);
rmseMean = nan(maxRows, 1);
rRMSEMean = nan(maxRows, 1);
biasMean = nan(maxRows, 1);
loaWidthMean = nan(maxRows, 1);
proportionalBiasSlopeMean = nan(maxRows, 1);
rowCount = 0;

for iParticipant = 1:numel(participants)
    participantMask = metricsTable.participant == participants(iParticipant);
    participantGroups = unique(strcat(metricsTable.type(participantMask), "|", metricsTable.unit(participantMask)), 'stable');

    for iGroup = 1:numel(participantGroups)
        groupTokens = split(participantGroups(iGroup), "|");
        currentType = groupTokens(1);
        currentUnit = groupTokens(2);
        groupMask = participantMask & metricsTable.type == currentType & metricsTable.unit == currentUnit;
        if ~any(groupMask)
            continue;
        end

        rowCount = rowCount + 1;
        participant(rowCount) = participants(iParticipant);
        signalGroup(rowCount) = currentType;
        unit(rowCount) = currentUnit;
        nSignals(rowCount) = sum(groupMask);
        pearsonMean(rowCount) = mean(metricsTable.Pearson(groupMask), 'omitnan');
        rmseMean(rowCount) = mean(metricsTable.RMSE(groupMask), 'omitnan');
        rRMSEMean(rowCount) = mean(metricsTable.rRMSE(groupMask), 'omitnan');
        biasMean(rowCount) = mean(metricsTable.Bias(groupMask), 'omitnan');
        loaWidthMean(rowCount) = mean(metricsTable.LoAUpper(groupMask) - metricsTable.LoALower(groupMask), 'omitnan');
        proportionalBiasSlopeMean(rowCount) = mean(metricsTable.ProportionalBiasSlope(groupMask), 'omitnan');
    end
end

summaryTable = table( ...
    participant(1:rowCount), ...
    signalGroup(1:rowCount), ...
    unit(1:rowCount), ...
    nSignals(1:rowCount), ...
    pearsonMean(1:rowCount), ...
    rmseMean(1:rowCount), ...
    rRMSEMean(1:rowCount), ...
    biasMean(1:rowCount), ...
    loaWidthMean(1:rowCount), ...
    proportionalBiasSlopeMean(1:rowCount), ...
    'VariableNames', {'participant', 'signalGroup', 'unit', 'nSignals', 'PearsonMean', 'RMSEMean', 'rRMSEMean', 'BiasMean', 'LoAWidthMean', 'ProportionalBiasSlopeMean'});
end


% Resamples sim and pose curves to a common length for comparison.
function [simAligned, poseAligned] = alignCurvesForComparison(simCurve, poseCurve)
targetLength = max(numel(simCurve), numel(poseCurve));
simAligned = resampleCurveToLength(simCurve, targetLength);
poseAligned = resampleCurveToLength(poseCurve, targetLength);
end


% Resamples curve to exactly targetLength samples via interpolation.
function curve = resampleCurveToLength(curve, targetLength)
curve = curve(:);
if numel(curve) == targetLength
    return;
end

if isscalar(curve)
    curve = repmat(curve, targetLength, 1);
    return;
end

xCurve = linspace(0, 1, numel(curve));
xTarget = linspace(0, 1, targetLength);
curve = interp1(xCurve, curve, xTarget, 'linear', 'extrap').';
end


% RMSE(x,y) normalized by the range of y, with NaN-safe guards.
function rRMSE = calculateRelativeRMSESafe(x, y)
denominator = 0.5 * ((max(x) - min(x)) + (max(y) - min(y)));
if denominator < eps
    rRMSE = NaN;
    return;
end

rRMSE = calculateRelativeRMSE(x, y) ./ 100;
end


% Pearson correlation coefficient with NaN/constant-signal guards.
function pearson = calculatePearsonSafe(x, y)
if isConstantSignal(x) || isConstantSignal(y)
    pearson = NaN;
    return;
end

pearson = calculateCORR(x, y);
end


% True if x has (near) zero variance.
function tf = isConstantSignal(x)
tf = max(x) - min(x) < eps;
end


% Applies a signal-specific correction to a pose curve (e.g. subtracting lumbar rotation) before comparison.
function yPose = adjustPoseCurveForComparison(sigName, yPose, yLumbar)
% Reshape to column vector.
% For hip_flexion_l and hip_flexion_r: add the simulated lumbar extension
% as a sample-wise offset, correcting the pose estimate's reference frame.
yPose = yPose(:);
if nargin < 3 || isempty(yLumbar)
    return;
end
if contains(sigName, 'hip_flexion')
    yLumbar = yLumbar(:);
    % Resample lumbar to match pose length if the two signals differ in length
    if numel(yLumbar) ~= numel(yPose)
        yLumbar = interp1(linspace(0, 1, numel(yLumbar)), yLumbar, ...
                          linspace(0, 1, numel(yPose)), 'linear', 'extrap');
        yLumbar = yLumbar(:);
    end
    yPose = yPose + yLumbar/2;
end
end


% Computes per-file kinetic (force/flow-sensor) comparison metrics for every trial.
function kineticPerFileTable = computeKineticComparisonPerFile(participantGroups, participantMetadata, flowConfig)
% Compare each modeled force waveform against the matched surfboard signals.
validateParticipantMetadata(participantGroups, participantMetadata);

maxRows = sum(arrayfun(@(group) numel(group.files), participantGroups));
participantId = strings(maxRows, 1);
participant = strings(maxRows, 1);
turnDirection = strings(maxRows, 1);
stance = strings(maxRows, 1);
resultFile = strings(maxRows, 1);
surfboardFile = strings(maxRows, 1);
hasFlowData = false(maxRows, 1);
hasVelocityData = false(maxRows, 1);
nModelSamples = nan(maxRows, 1);
nFlowSamples = nan(maxRows, 1);
nVelocitySamples = nan(maxRows, 1);
resultantFlowPearson = nan(maxRows, 1);
resultantFlowRMSEz = nan(maxRows, 1);
verticalFlowPearson = nan(maxRows, 1);
verticalFlowRMSEz = nan(maxRows, 1);
verticalFlowLagSamples = nan(maxRows, 1);
verticalFlowLagPercent = nan(maxRows, 1);
verticalFlowMaxXCorr = nan(maxRows, 1);
verticalFlowPeakLagSamples = nan(maxRows, 1);
verticalFlowPeakLagPercent = nan(maxRows, 1);
peakModeledResultantBW = nan(maxRows, 1);
peakModeledVerticalBW = nan(maxRows, 1);
peakFlowProxy = nan(maxRows, 1);
peakSurfboardVelocity = nan(maxRows, 1);
rowCount = 0;

for iParticipant = 1:numel(participantGroups)
    metadataRow = getParticipantMetadataRow(participantMetadata, participantGroups(iParticipant).name);

    for iFile = 1:numel(participantGroups(iParticipant).files)
        currentResultFile = participantGroups(iParticipant).files{iFile};
        resultObj = loadResultFile(currentResultFile);
        modeledSignals = extractModeledBoardForceSignals(resultObj, flowConfig.trimConfig);
        matchedSurfboardFile = lookupSurfboardFile(participantGroups(iParticipant).name, currentResultFile, flowConfig);
        [flowSignal, velocitySignal] = loadSurfboardSignals(matchedSurfboardFile, flowConfig);

        rowCount = rowCount + 1;
        participantId(rowCount) = string(participantGroups(iParticipant).name);
        participant(rowCount) = string(formatParticipantLabel(participantGroups(iParticipant).name, 1));
        turnDirection(rowCount) = string(metadataRow.turnDirection);
        stance(rowCount) = string(metadataRow.stance);
        resultFile(rowCount) = string(currentResultFile);
        surfboardFile(rowCount) = string(matchedSurfboardFile);
        nModelSamples(rowCount) = numel(modeledSignals.resultant);
        peakModeledResultantBW(rowCount) = max(modeledSignals.resultant, [], 'omitnan');
        peakModeledVerticalBW(rowCount) = max(modeledSignals.vertical, [], 'omitnan');

        if ~isempty(flowSignal)
            hasFlowData(rowCount) = true;
            nFlowSamples(rowCount) = numel(flowSignal);
            peakFlowProxy(rowCount) = max(flowSignal, [], 'omitnan');
            resultantFlowPearson(rowCount) = calculateWaveformPearson(modeledSignals.resultant, flowSignal);
            resultantFlowRMSEz(rowCount) = calculateStandardizedRMSE(modeledSignals.resultant, flowSignal);
            verticalFlowPearson(rowCount) = calculateWaveformPearson(modeledSignals.vertical, flowSignal);
            verticalFlowRMSEz(rowCount) = calculateStandardizedRMSE(modeledSignals.vertical, flowSignal);
            [verticalFlowLagSamples(rowCount), verticalFlowLagPercent(rowCount), verticalFlowMaxXCorr(rowCount)] = ...
                computeCrossCorrelationMetrics(modeledSignals.vertical, flowSignal, flowConfig.maxLagFraction);
            [verticalFlowPeakLagSamples(rowCount), verticalFlowPeakLagPercent(rowCount)] = ...
                computePeakLagMetrics(modeledSignals.vertical, flowSignal);
        end

        if ~isempty(velocitySignal)
            hasVelocityData(rowCount) = true;
            nVelocitySamples(rowCount) = numel(velocitySignal);
            peakSurfboardVelocity(rowCount) = max(velocitySignal, [], 'omitnan');
        end
    end
end

kineticPerFileTable = table( ...
    participantId(1:rowCount), ...
    participant(1:rowCount), ...
    turnDirection(1:rowCount), ...
    stance(1:rowCount), ...
    resultFile(1:rowCount), ...
    surfboardFile(1:rowCount), ...
    hasFlowData(1:rowCount), ...
    hasVelocityData(1:rowCount), ...
    nModelSamples(1:rowCount), ...
    nFlowSamples(1:rowCount), ...
    nVelocitySamples(1:rowCount), ...
    resultantFlowPearson(1:rowCount), ...
    resultantFlowRMSEz(1:rowCount), ...
    verticalFlowPearson(1:rowCount), ...
    verticalFlowRMSEz(1:rowCount), ...
    verticalFlowLagSamples(1:rowCount), ...
    verticalFlowLagPercent(1:rowCount), ...
    verticalFlowMaxXCorr(1:rowCount), ...
    verticalFlowPeakLagSamples(1:rowCount), ...
    verticalFlowPeakLagPercent(1:rowCount), ...
    peakModeledResultantBW(1:rowCount), ...
    peakModeledVerticalBW(1:rowCount), ...
    peakFlowProxy(1:rowCount), ...
    peakSurfboardVelocity(1:rowCount), ...
    'VariableNames', {'participantId', 'participant', 'turnDirection', 'stance', 'resultFile', 'surfboardFile', ...
    'hasFlowData', 'hasVelocityData', 'nModelSamples', 'nFlowSamples', 'nVelocitySamples', ...
    'ResultantFlowPearson', 'ResultantFlowRMSEz', 'VerticalFlowPearson', 'VerticalFlowRMSEz', ...
    'VerticalFlowLagSamples', 'VerticalFlowLagPercent', 'VerticalFlowMaxXCorr', ...
    'VerticalFlowPeakLagSamples', 'VerticalFlowPeakLagPercent', ...
    'PeakModeledResultantBW', 'PeakModeledVerticalBW', 'PeakFlowProxy', 'PeakSurfboardVelocity'});
end


% Aggregates per-file kinetic comparison metrics into per-participant summaries.
function kineticSummaryTable = summarizeKineticComparison(kineticPerFileTable)
if isempty(kineticPerFileTable)
    kineticSummaryTable = table();
    return;
end

participantIds = unique(kineticPerFileTable.participantId, 'stable');
nParticipants = numel(participantIds);
participant = strings(nParticipants, 1);
turnDirection = strings(nParticipants, 1);
stance = strings(nParticipants, 1);
nResultFiles = nan(nParticipants, 1);
nComparedFiles = nan(nParticipants, 1);
hasFlowData = false(nParticipants, 1);
hasVelocityData = false(nParticipants, 1);
resultantFlowPearsonMean = nan(nParticipants, 1);
resultantFlowRMSEzMean = nan(nParticipants, 1);
verticalFlowPearsonMean = nan(nParticipants, 1);
verticalFlowRMSEzMean = nan(nParticipants, 1);
verticalFlowLagSamplesMean = nan(nParticipants, 1);
verticalFlowLagPercentMean = nan(nParticipants, 1);
verticalFlowMaxXCorrMean = nan(nParticipants, 1);
verticalFlowPeakLagSamplesMean = nan(nParticipants, 1);
verticalFlowPeakLagPercentMean = nan(nParticipants, 1);
peakModeledResultantBWMean = nan(nParticipants, 1);
peakModeledVerticalBWMean = nan(nParticipants, 1);
peakFlowProxyMean = nan(nParticipants, 1);
peakSurfboardVelocityMean = nan(nParticipants, 1);

for iParticipant = 1:nParticipants
    currentMask = kineticPerFileTable.participantId == participantIds(iParticipant);
    comparedMask = currentMask & kineticPerFileTable.hasFlowData;
    velocityMask = currentMask & kineticPerFileTable.hasVelocityData;

    participant(iParticipant) = kineticPerFileTable.participant(find(currentMask, 1, 'first'));
    turnDirection(iParticipant) = kineticPerFileTable.turnDirection(find(currentMask, 1, 'first'));
    stance(iParticipant) = kineticPerFileTable.stance(find(currentMask, 1, 'first'));
    nResultFiles(iParticipant) = sum(currentMask);
    nComparedFiles(iParticipant) = sum(comparedMask);
    hasFlowData(iParticipant) = any(comparedMask);
    hasVelocityData(iParticipant) = any(velocityMask);
    resultantFlowPearsonMean(iParticipant) = mean(kineticPerFileTable.ResultantFlowPearson(comparedMask), 'omitnan');
    resultantFlowRMSEzMean(iParticipant) = mean(kineticPerFileTable.ResultantFlowRMSEz(comparedMask), 'omitnan');
    verticalFlowPearsonMean(iParticipant) = mean(kineticPerFileTable.VerticalFlowPearson(comparedMask), 'omitnan');
    verticalFlowRMSEzMean(iParticipant) = mean(kineticPerFileTable.VerticalFlowRMSEz(comparedMask), 'omitnan');
    verticalFlowLagSamplesMean(iParticipant) = mean(kineticPerFileTable.VerticalFlowLagSamples(comparedMask), 'omitnan');
    verticalFlowLagPercentMean(iParticipant) = mean(kineticPerFileTable.VerticalFlowLagPercent(comparedMask), 'omitnan');
    verticalFlowMaxXCorrMean(iParticipant) = mean(kineticPerFileTable.VerticalFlowMaxXCorr(comparedMask), 'omitnan');
    verticalFlowPeakLagSamplesMean(iParticipant) = mean(kineticPerFileTable.VerticalFlowPeakLagSamples(comparedMask), 'omitnan');
    verticalFlowPeakLagPercentMean(iParticipant) = mean(kineticPerFileTable.VerticalFlowPeakLagPercent(comparedMask), 'omitnan');
    peakModeledResultantBWMean(iParticipant) = mean(kineticPerFileTable.PeakModeledResultantBW(currentMask), 'omitnan');
    peakModeledVerticalBWMean(iParticipant) = mean(kineticPerFileTable.PeakModeledVerticalBW(currentMask), 'omitnan');
    peakFlowProxyMean(iParticipant) = mean(kineticPerFileTable.PeakFlowProxy(comparedMask), 'omitnan');
    peakSurfboardVelocityMean(iParticipant) = mean(kineticPerFileTable.PeakSurfboardVelocity(velocityMask), 'omitnan');
end

kineticSummaryTable = table( ...
    participantIds, ...
    participant, ...
    turnDirection, ...
    stance, ...
    nResultFiles, ...
    nComparedFiles, ...
    hasFlowData, ...
    hasVelocityData, ...
    resultantFlowPearsonMean, ...
    resultantFlowRMSEzMean, ...
    verticalFlowPearsonMean, ...
    verticalFlowRMSEzMean, ...
    verticalFlowLagSamplesMean, ...
    verticalFlowLagPercentMean, ...
    verticalFlowMaxXCorrMean, ...
    verticalFlowPeakLagSamplesMean, ...
    verticalFlowPeakLagPercentMean, ...
    peakModeledResultantBWMean, ...
    peakModeledVerticalBWMean, ...
    peakFlowProxyMean, ...
    peakSurfboardVelocityMean, ...
    'VariableNames', {'participantId', 'participant', 'turnDirection', 'stance', 'nResultFiles', 'nComparedFiles', ...
    'hasFlowData', 'hasVelocityData', 'ResultantFlowPearsonMean', 'ResultantFlowRMSEzMean', ...
    'VerticalFlowPearsonMean', 'VerticalFlowRMSEzMean', 'VerticalFlowLagSamplesMean', ...
    'VerticalFlowLagPercentMean', 'VerticalFlowMaxXCorrMean', 'VerticalFlowPeakLagSamplesMean', ...
    'VerticalFlowPeakLagPercentMean', 'PeakModeledResultantBWMean', ...
    'PeakModeledVerticalBWMean', 'PeakFlowProxyMean', 'PeakSurfboardVelocityMean'});
end


% Runs the continuous (sample-by-sample) statistical comparison between modeled and sensor force waveforms.
function [continuousSummaryTable, continuousPhaseTable] = computeKineticContinuousComparison(waveformPairs, flowConfig)
% Run sample-wise statistics on the normalized force-flow difference curves.
if isempty(waveformPairs)
    continuousSummaryTable = table();
    continuousPhaseTable = table();
    return;
end

groupNames = ["all"; "frontside"; "backside"];
signalFields = {'resultantDiff', 'verticalDiff'};
signalLabels = ["resultant_vs_flow_z"; "vertical_vs_flow_z"];
maxRows = numel(groupNames) * numel(signalFields);
grouping = strings(maxRows, 1);
signalComparison = strings(maxRows, 1);
analysisStatus = strings(maxRows, 1);
nComparedFiles = nan(maxRows, 1);
nNormalizedSamples = nan(maxRows, 1);
meanAbsStandardizedDifference = nan(maxRows, 1);
maxAbsTStatistic = nan(maxRows, 1);
minPValue = nan(maxRows, 1);
minAdjustedPValue = nan(maxRows, 1);
nSignificantSamples = nan(maxRows, 1);
significantPhaseCoveragePercent = nan(maxRows, 1);
largestSignificantPhaseStartPercent = nan(maxRows, 1);
largestSignificantPhaseEndPercent = nan(maxRows, 1);
largestSignificantPhaseDurationPercent = nan(maxRows, 1);
summaryRowCount = 0;

phaseGrouping = strings(0, 1);
phaseSignalComparison = strings(0, 1);
phaseIndex = zeros(0, 1);
phaseStartPercent = zeros(0, 1);
phaseEndPercent = zeros(0, 1);
phaseDurationPercent = zeros(0, 1);
phasePeakAbsTStatistic = zeros(0, 1);
phaseMinAdjustedPValue = zeros(0, 1);

for iGroup = 1:numel(groupNames)
    switch groupNames(iGroup)
        case "all"
            groupMask = true(height(waveformPairs), 1);
        otherwise
            groupMask = waveformPairs.turnDirection == groupNames(iGroup);
    end

    for iSignal = 1:numel(signalFields)
        diffMatrix = assembleCurveMatrix(waveformPairs.(signalFields{iSignal})(groupMask), flowConfig.normalizedSamples);
        [status, meanAbsDiff, tStats, pValues, adjustedPValues, significantMask] = ...
            analyzeContinuousDifferenceMatrix(diffMatrix, flowConfig.significanceAlpha);
        phaseRanges = maskToIndexRanges(significantMask);
        [largestStart, largestEnd, largestDuration] = summarizeLargestPhaseRange(phaseRanges, flowConfig.normalizedSamples);

        summaryRowCount = summaryRowCount + 1;
        grouping(summaryRowCount) = groupNames(iGroup);
        signalComparison(summaryRowCount) = signalLabels(iSignal);
        analysisStatus(summaryRowCount) = status;
        nComparedFiles(summaryRowCount) = size(diffMatrix, 2);
        nNormalizedSamples(summaryRowCount) = size(diffMatrix, 1);
        meanAbsStandardizedDifference(summaryRowCount) = meanAbsDiff;
        maxAbsTStatistic(summaryRowCount) = max(abs(tStats), [], 'omitnan');
        minPValue(summaryRowCount) = min(pValues, [], 'omitnan');
        minAdjustedPValue(summaryRowCount) = min(adjustedPValues, [], 'omitnan');
        nSignificantSamples(summaryRowCount) = sum(significantMask);
        significantPhaseCoveragePercent(summaryRowCount) = 100 * sum(significantMask) / max(size(diffMatrix, 1), 1);
        largestSignificantPhaseStartPercent(summaryRowCount) = largestStart;
        largestSignificantPhaseEndPercent(summaryRowCount) = largestEnd;
        largestSignificantPhaseDurationPercent(summaryRowCount) = largestDuration;

        for iPhase = 1:size(phaseRanges, 1)
            currentRange = phaseRanges(iPhase, 1):phaseRanges(iPhase, 2);
            phaseGrouping(end + 1, 1) = groupNames(iGroup); %#ok<AGROW>
            phaseSignalComparison(end + 1, 1) = signalLabels(iSignal); %#ok<AGROW>
            phaseIndex(end + 1, 1) = iPhase; %#ok<AGROW>
            phaseStartPercent(end + 1, 1) = indexToPercent(phaseRanges(iPhase, 1), flowConfig.normalizedSamples); %#ok<AGROW>
            phaseEndPercent(end + 1, 1) = indexToPercent(phaseRanges(iPhase, 2), flowConfig.normalizedSamples); %#ok<AGROW>
            phaseDurationPercent(end + 1, 1) = phaseEndPercent(end) - phaseStartPercent(end); %#ok<AGROW>
            phasePeakAbsTStatistic(end + 1, 1) = max(abs(tStats(currentRange)), [], 'omitnan'); %#ok<AGROW>
            phaseMinAdjustedPValue(end + 1, 1) = min(adjustedPValues(currentRange), [], 'omitnan'); %#ok<AGROW>
        end
    end
end

continuousSummaryTable = table( ...
    grouping(1:summaryRowCount), ...
    signalComparison(1:summaryRowCount), ...
    analysisStatus(1:summaryRowCount), ...
    nComparedFiles(1:summaryRowCount), ...
    nNormalizedSamples(1:summaryRowCount), ...
    meanAbsStandardizedDifference(1:summaryRowCount), ...
    maxAbsTStatistic(1:summaryRowCount), ...
    minPValue(1:summaryRowCount), ...
    minAdjustedPValue(1:summaryRowCount), ...
    nSignificantSamples(1:summaryRowCount), ...
    significantPhaseCoveragePercent(1:summaryRowCount), ...
    largestSignificantPhaseStartPercent(1:summaryRowCount), ...
    largestSignificantPhaseEndPercent(1:summaryRowCount), ...
    largestSignificantPhaseDurationPercent(1:summaryRowCount), ...
    'VariableNames', {'grouping', 'signalComparison', 'analysisStatus', 'nComparedFiles', 'nNormalizedSamples', ...
    'MeanAbsStandardizedDifference', 'MaxAbsTStatistic', 'MinPValue', 'MinAdjustedPValue', ...
    'NSignificantSamples', 'SignificantPhaseCoveragePercent', 'LargestSignificantPhaseStartPercent', ...
    'LargestSignificantPhaseEndPercent', 'LargestSignificantPhaseDurationPercent'});

continuousPhaseTable = table( ...
    phaseGrouping, ...
    phaseSignalComparison, ...
    phaseIndex, ...
    phaseStartPercent, ...
    phaseEndPercent, ...
    phaseDurationPercent, ...
    phasePeakAbsTStatistic, ...
    phaseMinAdjustedPValue, ...
    'VariableNames', {'grouping', 'signalComparison', 'phaseIndex', 'phaseStartPercent', 'phaseEndPercent', ...
    'phaseDurationPercent', 'phasePeakAbsTStatistic', 'phaseMinAdjustedPValue'});
end


% Loads and time-normalizes matched model/sensor force waveform pairs for every trial.
function waveformPairs = collectNormalizedKineticWaveformPairs(participantGroups, participantMetadata, flowConfig)
% Gather matched, normalized force-flow waveform pairs for phase statistics.
validateParticipantMetadata(participantGroups, participantMetadata);

maxRows = sum(arrayfun(@(group) numel(group.files), participantGroups));
participantId = strings(maxRows, 1);
participant = strings(maxRows, 1);
turnDirection = strings(maxRows, 1);
stance = strings(maxRows, 1);
resultFile = strings(maxRows, 1);
surfboardFile = strings(maxRows, 1);
resultantDiff = cell(maxRows, 1);
verticalDiff = cell(maxRows, 1);
yTotalDiff = cell(maxRows, 1);
resultantModel = cell(maxRows, 1);
verticalModel = cell(maxRows, 1);
yTotalModel = cell(maxRows, 1);
resultantSensor = cell(maxRows, 1);
verticalSensor = cell(maxRows, 1);
yTotalSensor = cell(maxRows, 1);
rowCount = 0;

for iParticipant = 1:numel(participantGroups)
    metadataRow = getParticipantMetadataRow(participantMetadata, participantGroups(iParticipant).name);

    for iFile = 1:numel(participantGroups(iParticipant).files)
        currentResultFile = participantGroups(iParticipant).files{iFile};
        matchedSurfboardFile = lookupSurfboardFile(participantGroups(iParticipant).name, currentResultFile, flowConfig);
        [flowSignal, ~] = loadSurfboardSignals(matchedSurfboardFile, flowConfig);
        if isempty(flowSignal)
            continue;
        end

        resultObj = loadResultFile(currentResultFile);
        modeledSignals = extractModeledBoardForceSignals(resultObj, flowConfig.trimConfig);

        rowCount = rowCount + 1;
        participantId(rowCount) = string(participantGroups(iParticipant).name);
        participant(rowCount) = string(formatParticipantLabel(participantGroups(iParticipant).name, 1));
        turnDirection(rowCount) = string(metadataRow.turnDirection);
        stance(rowCount) = string(metadataRow.stance);
        resultFile(rowCount) = string(currentResultFile);
        surfboardFile(rowCount) = string(matchedSurfboardFile);
        [resultantDiff{rowCount}, resultantModel{rowCount}, resultantSensor{rowCount}] = ...
            createStandardizedDifferenceCurve(modeledSignals.resultant, flowSignal, flowConfig.normalizedSamples);
        [yTotalDiff{rowCount}, yTotalModel{rowCount}, yTotalSensor{rowCount}] = ...
            createStandardizedDifferenceCurve(modeledSignals.grfYTotal, flowSignal, flowConfig.normalizedSamples);
        % Keep legacy aliases for backward compatibility with downstream summaries.
        verticalDiff{rowCount} = yTotalDiff{rowCount};
        verticalModel{rowCount} = yTotalModel{rowCount};
        verticalSensor{rowCount} = yTotalSensor{rowCount};
    end
end

waveformPairs = table( ...
    participantId(1:rowCount), ...
    participant(1:rowCount), ...
    turnDirection(1:rowCount), ...
    stance(1:rowCount), ...
    resultFile(1:rowCount), ...
    surfboardFile(1:rowCount), ...
    resultantModel(1:rowCount), ...
    verticalModel(1:rowCount), ...
    resultantSensor(1:rowCount), ...
    verticalSensor(1:rowCount), ...
    yTotalModel(1:rowCount), ...
    yTotalSensor(1:rowCount), ...
    resultantDiff(1:rowCount), ...
    verticalDiff(1:rowCount), ...
    yTotalDiff(1:rowCount), ...
    'VariableNames', {'participantId', 'participant', 'turnDirection', 'stance', 'resultFile', 'surfboardFile', ...
    'resultantModel', 'verticalModel', 'resultantSensor', 'verticalSensor', ...
    'yTotalModel', 'yTotalSensor', 'resultantDiff', 'verticalDiff', 'yTotalDiff'});
end


% Builds a standardized (z-scored) difference curve between model and flow-sensor signals.
function [diffCurve, modelCurve, flowCurve] = createStandardizedDifferenceCurve(modelSignal, flowSignal, targetLength)
modelCurve = resampleCurveToLength(modelSignal, targetLength);
flowCurve = resampleCurveToLength(flowSignal, targetLength);
modelCurve = standardizeSignal(modelCurve);
flowCurve = standardizeSignal(flowCurve);
diffCurve = modelCurve - flowCurve;
end


% Stacks a cell array of curves into a numeric matrix, resampled to targetLength.
function curveMatrix = assembleCurveMatrix(curveSet, targetLength)
curveMatrix = nan(targetLength, numel(curveSet));
for iCurve = 1:numel(curveSet)
    if isempty(curveSet{iCurve})
        continue;
    end
    curveMatrix(:, iCurve) = resampleCurveToLength(curveSet{iCurve}, targetLength);
end

curveMatrix = curveMatrix(:, any(isfinite(curveMatrix), 1));
end


% Runs a pointwise one-sample t-test with FDR correction across a difference-curve matrix.
function [status, meanAbsDiff, tStats, pValues, adjustedPValues, significantMask] = analyzeContinuousDifferenceMatrix(diffMatrix, alpha)
nSamples = size(diffMatrix, 1);
tStats = nan(nSamples, 1);
pValues = nan(nSamples, 1);
adjustedPValues = nan(nSamples, 1);
significantMask = false(nSamples, 1);

if isempty(diffMatrix)
    status = "no_flow_data";
    meanAbsDiff = NaN;
    return;
end

meanAbsDiff = mean(abs(diffMatrix), 'all', 'omitnan');
if size(diffMatrix, 2) < 2
    status = "insufficient_sample_size";
    return;
end

[tStats, pValues] = calculatePointwiseOneSampleT(diffMatrix);
[significantMask, adjustedPValues] = benjaminiHochberg(pValues, alpha);
status = "ok";
end


% Computes a one-sample t-statistic and p-value at every sample/column of diffMatrix.
function [tStats, pValues] = calculatePointwiseOneSampleT(diffMatrix)
nSamples = size(diffMatrix, 1);
tStats = nan(nSamples, 1);
pValues = nan(nSamples, 1);

for iSample = 1:nSamples
    values = diffMatrix(iSample, :);
    values = values(isfinite(values));
    [tStats(iSample), pValues(iSample)] = calculateOneSampleTStatistic(values);
end
end


% One-sample t-test of values against zero.
function [tStat, pValue] = calculateOneSampleTStatistic(values)
values = values(:);
values = values(isfinite(values));

if numel(values) < 2
    tStat = NaN;
    pValue = NaN;
    return;
end

sampleMean = mean(values);
sampleStd = std(values, 0);
if sampleStd < eps
    if abs(sampleMean) < eps
        tStat = 0;
        pValue = 1;
    else
        tStat = sign(sampleMean) * Inf;
        pValue = 0;
    end
    return;
end

tStat = sampleMean / (sampleStd / sqrt(numel(values)));
pValue = twoTailedTPValue(tStat, numel(values) - 1);
end


% Benjamini-Hochberg FDR correction for a vector of p-values.
function [significantMask, adjustedPValues] = benjaminiHochberg(pValues, alpha)
significantMask = false(size(pValues));
adjustedPValues = nan(size(pValues));

validMask = isfinite(pValues);
if ~any(validMask)
    return;
end

validP = pValues(validMask);
[sortedP, order] = sort(validP(:), 'ascend');
m = numel(sortedP);
thresholds = alpha * (1:m).' / m;
passMask = sortedP <= thresholds;

adjustedSorted = (m ./ (1:m).') .* sortedP;
adjustedSorted = min(1, flipud(cummin(flipud(adjustedSorted))));

adjustedValid = nan(m, 1);
adjustedValid(order) = adjustedSorted;
adjustedPValues(validMask) = adjustedValid;

if any(passMask)
    cutoff = sortedP(find(passMask, 1, 'last'));
    significantMask(validMask) = validP <= cutoff;
end
end


% Converts a logical mask into a list of contiguous [start end] index ranges.
function phaseRanges = maskToIndexRanges(mask)
mask = logical(mask(:));
if ~any(mask)
    phaseRanges = zeros(0, 2);
    return;
end

changePoints = diff([false; mask; false]);
startIdx = find(changePoints == 1);
endIdx = find(changePoints == -1) - 1;
phaseRanges = [startIdx, endIdx];
end


% Reports the start/end/duration (in %) of the largest contiguous phase range.
function [startPercent, endPercent, durationPercent] = summarizeLargestPhaseRange(phaseRanges, nSamples)
startPercent = NaN;
endPercent = NaN;
durationPercent = NaN;

if isempty(phaseRanges)
    return;
end

durations = phaseRanges(:, 2) - phaseRanges(:, 1);
[~, maxIdx] = max(durations);
startPercent = indexToPercent(phaseRanges(maxIdx, 1), nSamples);
endPercent = indexToPercent(phaseRanges(maxIdx, 2), nSamples);
durationPercent = endPercent - startPercent;
end


% Converts a sample index to a percentage of the gait/turn cycle.
function percent = indexToPercent(indexValue, nSamples)
if nSamples <= 1
    percent = 0;
    return;
end

percent = 100 * (indexValue - 1) / (nSamples - 1);
end


% Builds a per-participant table of biomechanics summary metrics for group comparison.
function biomechanicsParticipantTable = computeBiomechanicsParticipantMetrics(anglePlotTable, angleSeries, momentPlotTable, momentSeries, participantGroups, participantMetadata, primaryAngleNames, kineticSummaryTable)
validateParticipantMetadata(participantGroups, participantMetadata);

baseAngleNames = getPrimaryAngleBaseNames(primaryAngleNames);
participantId = strings(numel(participantGroups), 1);
participant = strings(numel(participantGroups), 1);
turnDirection = strings(numel(participantGroups), 1);
stance = strings(numel(participantGroups), 1);
nResultFiles = nan(numel(participantGroups), 1);
nComparedFiles = nan(numel(participantGroups), 1);
hasFlowData = false(numel(participantGroups), 1);
resultantFlowPearsonMean = nan(numel(participantGroups), 1);
resultantFlowRMSEzMean = nan(numel(participantGroups), 1);
verticalFlowPearsonMean = nan(numel(participantGroups), 1);
verticalFlowRMSEzMean = nan(numel(participantGroups), 1);
verticalFlowLagPercentMean = nan(numel(participantGroups), 1);
verticalFlowMaxXCorrMean = nan(numel(participantGroups), 1);
verticalFlowPeakLagPercentMean = nan(numel(participantGroups), 1);
peakModeledResultantBWMean = nan(numel(participantGroups), 1);
peakModeledVerticalBWMean = nan(numel(participantGroups), 1);
peakFlowProxyMean = nan(numel(participantGroups), 1);
peakSurfboardVelocityMean = nan(numel(participantGroups), 1);

participantMetrics = struct();
for iAngle = 1:numel(baseAngleNames)
    frontPeakName = matlab.lang.makeValidName(sprintf('peakAbsModelAngle_frontFoot_%s', baseAngleNames{iAngle}));
    frontRangeName = matlab.lang.makeValidName(sprintf('rangeModelAngle_frontFoot_%s', baseAngleNames{iAngle}));
    rearPeakName = matlab.lang.makeValidName(sprintf('peakAbsModelAngle_rearFoot_%s', baseAngleNames{iAngle}));
    rearRangeName = matlab.lang.makeValidName(sprintf('rangeModelAngle_rearFoot_%s', baseAngleNames{iAngle}));
    participantMetrics.(frontPeakName) = nan(numel(participantGroups), 1);
    participantMetrics.(frontRangeName) = nan(numel(participantGroups), 1);
    participantMetrics.(rearPeakName) = nan(numel(participantGroups), 1);
    participantMetrics.(rearRangeName) = nan(numel(participantGroups), 1);
    frontMomentPeakName = matlab.lang.makeValidName(sprintf('peakAbsModelMoment_frontFoot_%s', baseAngleNames{iAngle}));
    rearMomentPeakName = matlab.lang.makeValidName(sprintf('peakAbsModelMoment_rearFoot_%s', baseAngleNames{iAngle}));
    participantMetrics.(frontMomentPeakName) = nan(numel(participantGroups), 1);
    participantMetrics.(rearMomentPeakName) = nan(numel(participantGroups), 1);
end

for iParticipant = 1:numel(participantGroups)
    metadataRow = getParticipantMetadataRow(participantMetadata, participantGroups(iParticipant).name);
    participantId(iParticipant) = string(participantGroups(iParticipant).name);
    participant(iParticipant) = string(formatParticipantLabel(participantGroups(iParticipant).name, 1));
    turnDirection(iParticipant) = string(metadataRow.turnDirection);
    stance(iParticipant) = string(metadataRow.stance);
    nResultFiles(iParticipant) = numel(participantGroups(iParticipant).files);

    if ~isempty(kineticSummaryTable)
        kineticMask = kineticSummaryTable.participantId == participantId(iParticipant);
        if any(kineticMask)
            kineticRow = kineticSummaryTable(find(kineticMask, 1, 'first'), :);
            nComparedFiles(iParticipant) = kineticRow.nComparedFiles;
            hasFlowData(iParticipant) = kineticRow.hasFlowData;
            resultantFlowPearsonMean(iParticipant) = kineticRow.ResultantFlowPearsonMean;
            resultantFlowRMSEzMean(iParticipant) = kineticRow.ResultantFlowRMSEzMean;
            verticalFlowPearsonMean(iParticipant) = kineticRow.VerticalFlowPearsonMean;
            verticalFlowRMSEzMean(iParticipant) = kineticRow.VerticalFlowRMSEzMean;
            verticalFlowLagPercentMean(iParticipant) = kineticRow.VerticalFlowLagPercentMean;
            verticalFlowMaxXCorrMean(iParticipant) = kineticRow.VerticalFlowMaxXCorrMean;
            verticalFlowPeakLagPercentMean(iParticipant) = kineticRow.VerticalFlowPeakLagPercentMean;
            peakModeledResultantBWMean(iParticipant) = kineticRow.PeakModeledResultantBWMean;
            peakModeledVerticalBWMean(iParticipant) = kineticRow.PeakModeledVerticalBWMean;
            peakFlowProxyMean(iParticipant) = kineticRow.PeakFlowProxyMean;
            peakSurfboardVelocityMean(iParticipant) = kineticRow.PeakSurfboardVelocityMean;
        end
    end

    for iAngle = 1:numel(baseAngleNames)
        frontCurve = getFootSignalCurve(anglePlotTable, angleSeries(iParticipant), 'angle', baseAngleNames{iAngle}, stance(iParticipant), "front");
        rearCurve = getFootSignalCurve(anglePlotTable, angleSeries(iParticipant), 'angle', baseAngleNames{iAngle}, stance(iParticipant), "rear");
        frontMomentCurve = getFootSignalCurve(momentPlotTable, momentSeries(iParticipant), 'moment', baseAngleNames{iAngle}, stance(iParticipant), "front");
        rearMomentCurve = getFootSignalCurve(momentPlotTable, momentSeries(iParticipant), 'moment', baseAngleNames{iAngle}, stance(iParticipant), "rear");

        frontPeakName = matlab.lang.makeValidName(sprintf('peakAbsModelAngle_frontFoot_%s', baseAngleNames{iAngle}));
        frontRangeName = matlab.lang.makeValidName(sprintf('rangeModelAngle_frontFoot_%s', baseAngleNames{iAngle}));
        rearPeakName = matlab.lang.makeValidName(sprintf('peakAbsModelAngle_rearFoot_%s', baseAngleNames{iAngle}));
        rearRangeName = matlab.lang.makeValidName(sprintf('rangeModelAngle_rearFoot_%s', baseAngleNames{iAngle}));
        frontMomentPeakName = matlab.lang.makeValidName(sprintf('peakAbsModelMoment_frontFoot_%s', baseAngleNames{iAngle}));
        rearMomentPeakName = matlab.lang.makeValidName(sprintf('peakAbsModelMoment_rearFoot_%s', baseAngleNames{iAngle}));

        participantMetrics.(frontPeakName)(iParticipant) = calculatePeakAbsSafe(frontCurve);
        participantMetrics.(frontRangeName)(iParticipant) = calculateRangeSafe(frontCurve);
        participantMetrics.(rearPeakName)(iParticipant) = calculatePeakAbsSafe(rearCurve);
        participantMetrics.(rearRangeName)(iParticipant) = calculateRangeSafe(rearCurve);
        participantMetrics.(frontMomentPeakName)(iParticipant) = calculatePeakAbsSafe(frontMomentCurve);
        participantMetrics.(rearMomentPeakName)(iParticipant) = calculatePeakAbsSafe(rearMomentCurve);
    end
end

biomechanicsParticipantTable = table( ...
    participantId, ...
    participant, ...
    turnDirection, ...
    stance, ...
    nResultFiles, ...
    nComparedFiles, ...
    hasFlowData, ...
    resultantFlowPearsonMean, ...
    resultantFlowRMSEzMean, ...
    verticalFlowPearsonMean, ...
    verticalFlowRMSEzMean, ...
    verticalFlowLagPercentMean, ...
    verticalFlowMaxXCorrMean, ...
    verticalFlowPeakLagPercentMean, ...
    peakModeledResultantBWMean, ...
    peakModeledVerticalBWMean, ...
    peakFlowProxyMean, ...
    peakSurfboardVelocityMean, ...
    'VariableNames', {'participantId', 'participant', 'turnDirection', 'stance', 'nResultFiles', 'nComparedFiles', ...
    'hasFlowData', 'ResultantFlowPearsonMean', 'ResultantFlowRMSEzMean', 'VerticalFlowPearsonMean', ...
    'VerticalFlowRMSEzMean', 'VerticalFlowLagPercentMean', 'VerticalFlowMaxXCorrMean', 'VerticalFlowPeakLagPercentMean', ...
    'PeakModeledResultantBWMean', 'PeakModeledVerticalBWMean', 'PeakFlowProxyMean', 'PeakSurfboardVelocityMean'});

metricNames = fieldnames(participantMetrics);
for iMetric = 1:numel(metricNames)
    biomechanicsParticipantTable.(metricNames{iMetric}) = participantMetrics.(metricNames{iMetric});
end
end


% Descriptively compares participant-level metric values between turn
% directions. With one value per surfer (two frontside, one backside) no
% inferential test or standardised effect size is meaningful, so raw values
% are reported and the spread between the frontside surfers is used as a
% reference for inter-individual variability: the backside surfer is flagged
% when it differs from every frontside surfer by more than that spread.
function biomechanicsGroupTable = compareTurnDirections(biomechanicsParticipantTable)
if isempty(biomechanicsParticipantTable)
    biomechanicsGroupTable = table();
    return;
end

frontMask = biomechanicsParticipantTable.turnDirection == "frontside";
backMask = biomechanicsParticipantTable.turnDirection == "backside";
metricNames = biomechanicsParticipantTable.Properties.VariableNames;
metricNames = metricNames(varfun(@isnumeric, biomechanicsParticipantTable, 'OutputFormat', 'uniform'));
metricNames = setdiff(metricNames, {'nResultFiles', 'nComparedFiles'}, 'stable');

nMetrics = numel(metricNames);
metric = strings(nMetrics, 1);
unit = strings(nMetrics, 1);
nFrontside = nan(nMetrics, 1);
nBackside = nan(nMetrics, 1);
frontsideMean = nan(nMetrics, 1);
frontsideMin = nan(nMetrics, 1);
frontsideMax = nan(nMetrics, 1);
frontsideSpread = nan(nMetrics, 1);
backsideMean = nan(nMetrics, 1);
meanDifference = nan(nMetrics, 1);
minAbsDiffBackVsFront = nan(nMetrics, 1);
backsideExceedsFrontsideSpread = false(nMetrics, 1);

for iMetric = 1:nMetrics
    currentMetric = metricNames{iMetric};
    frontValues = biomechanicsParticipantTable.(currentMetric)(frontMask);
    backValues = biomechanicsParticipantTable.(currentMetric)(backMask);
    frontValues = frontValues(isfinite(frontValues));
    backValues = backValues(isfinite(backValues));

    metric(iMetric) = string(currentMetric);
    unit(iMetric) = string(inferMetricUnit(currentMetric));
    nFrontside(iMetric) = numel(frontValues);
    nBackside(iMetric) = numel(backValues);
    if ~isempty(frontValues)
        frontsideMean(iMetric) = mean(frontValues);
        frontsideMin(iMetric) = min(frontValues);
        frontsideMax(iMetric) = max(frontValues);
    end
    if numel(frontValues) >= 2
        frontsideSpread(iMetric) = frontsideMax(iMetric) - frontsideMin(iMetric);
    end
    if ~isempty(backValues)
        backsideMean(iMetric) = mean(backValues);
    end
    meanDifference(iMetric) = frontsideMean(iMetric) - backsideMean(iMetric);
    if ~isempty(frontValues) && ~isempty(backValues)
        minAbsDiffBackVsFront(iMetric) = min(abs(backValues(:).' - frontValues(:)), [], 'all');
        backsideExceedsFrontsideSpread(iMetric) = isfinite(frontsideSpread(iMetric)) && ...
            minAbsDiffBackVsFront(iMetric) > frontsideSpread(iMetric);
    end
end

biomechanicsGroupTable = table( ...
    metric, ...
    unit, ...
    nFrontside, ...
    nBackside, ...
    frontsideMean, ...
    frontsideMin, ...
    frontsideMax, ...
    frontsideSpread, ...
    backsideMean, ...
    meanDifference, ...
    minAbsDiffBackVsFront, ...
    backsideExceedsFrontsideSpread, ...
    'VariableNames', {'metric', 'unit', 'nFrontside', 'nBackside', 'frontsideMean', ...
    'frontsideMin', 'frontsideMax', 'frontsideSpread', 'backsideMean', 'meanDifference', ...
    'minAbsDiffBacksideVsFrontside', 'backsideExceedsFrontsideSpread'});
end


% function sensorSummarySeries = computeSurfboardSensorSeries(participantGroups, flowConfig)
% sensorSummarySeries = repmat(createEmptySensorSummary(), numel(participantGroups), 1);
% 
% for iParticipant = 1:numel(participantGroups)
%     matchedSurfboardFiles = cell(numel(participantGroups(iParticipant).files), 1);
%     for iFile = 1:numel(participantGroups(iParticipant).files)
%         matchedSurfboardFiles{iFile} = lookupSurfboardFile(participantGroups(iParticipant).name, participantGroups(iParticipant).files{iFile}, flowConfig);
%     end
%     matchedSurfboardFiles = unique(matchedSurfboardFiles(~cellfun(@isempty, matchedSurfboardFiles)), 'stable');
% 
%     flowCurves = cell(numel(matchedSurfboardFiles), 1);
%     velocityCurves = cell(numel(matchedSurfboardFiles), 1);
%     for iFile = 1:numel(matchedSurfboardFiles)
%         [flowCurves{iFile}, velocityCurves{iFile}] = loadSurfboardSignals(matchedSurfboardFiles{iFile}, flowConfig);
%     end
% 
%     [flowMean, flowStd] = summarizeCurveSet(flowCurves);
%     [velocityMean, velocityStd] = summarizeCurveSet(velocityCurves);
% 
%     sensorSummarySeries(iParticipant).name = participantGroups(iParticipant).name;
%     sensorSummarySeries(iParticipant).label = formatParticipantLabel(participantGroups(iParticipant).name, 1);
%     sensorSummarySeries(iParticipant).nFiles = numel(matchedSurfboardFiles);
%     sensorSummarySeries(iParticipant).flowMean = flowMean;
%     sensorSummarySeries(iParticipant).flowStd = flowStd;
%     sensorSummarySeries(iParticipant).flowTrials = normalizeTrialSet(flowCurves);
%     sensorSummarySeries(iParticipant).velocityMean = velocityMean;
%     sensorSummarySeries(iParticipant).velocityStd = velocityStd;
%     sensorSummarySeries(iParticipant).velocityTrials = normalizeTrialSet(velocityCurves);
% end
% end

% Loads and summarizes raw surfboard flow-sensor signals per participant.
function sensorSummarySeries = computeSurfboardSensorSeries(participantGroups, flowConfig)
sensorSummarySeries = repmat(createEmptySensorSummary(), numel(participantGroups), 1);

for iParticipant = 1:numel(participantGroups)
    matchedSurfboardFiles = cell(numel(participantGroups(iParticipant).files), 1);
    for iFile = 1:numel(participantGroups(iParticipant).files)
        matchedSurfboardFiles{iFile} = lookupSurfboardFile(participantGroups(iParticipant).name, participantGroups(iParticipant).files{iFile}, flowConfig);
    end
    matchedSurfboardFiles = unique(matchedSurfboardFiles(~cellfun(@isempty, matchedSurfboardFiles)), 'stable');

    flowCurves     = cell(numel(matchedSurfboardFiles), 1);
    velocityCurves = cell(numel(matchedSurfboardFiles), 1);
    for iFile = 1:numel(matchedSurfboardFiles)
        [flowCurves{iFile}, velocityCurves{iFile}] = loadSurfboardSignals(matchedSurfboardFiles{iFile}, flowConfig);
    end

    % Align curves to the first trial via cross-correlation before summarizing
    flowCurves     = alignCurvesToReference(flowCurves);
    velocityCurves = alignCurvesToReference(velocityCurves);

    [flowMean,     flowStd]     = summarizeCurveSet(flowCurves);
    [velocityMean, velocityStd] = summarizeCurveSet(velocityCurves);

    sensorSummarySeries(iParticipant).name          = participantGroups(iParticipant).name;
    sensorSummarySeries(iParticipant).label         = formatParticipantLabel(participantGroups(iParticipant).name, 1);
    sensorSummarySeries(iParticipant).nFiles        = numel(matchedSurfboardFiles);
    sensorSummarySeries(iParticipant).flowMean      = flowMean;
    sensorSummarySeries(iParticipant).flowStd       = flowStd;
    sensorSummarySeries(iParticipant).flowTrials    = normalizeTrialSet(flowCurves);
    sensorSummarySeries(iParticipant).velocityMean  = velocityMean;
    sensorSummarySeries(iParticipant).velocityStd   = velocityStd;
    sensorSummarySeries(iParticipant).velocityTrials = normalizeTrialSet(velocityCurves);
end
end


% Cross-correlation-aligns a set of curves to a common reference.
function alignedCurves = alignCurvesToReference(curves)
% Shift each curve to maximise cross-correlation with the first trial.
% Curves are circularly shifted so no data is lost and all stay the same length.
alignedCurves = curves;
if numel(curves) < 2
    return;
end

% Use the first trial as the reference
ref = curves{1};
ref = ref - mean(ref, 'omitnan');   % zero-mean for cleaner xcorr

for i = 2:numel(curves)
    sig = curves{i};
    sig = sig - mean(sig, 'omitnan');

    % Cross-correlate and find the lag of the peak
    [xc, lags] = xcorr(ref, sig);
    [~, peakIdx] = max(xc);
    lag = lags(peakIdx);

    % Apply circular shift by the detected lag
    alignedCurves{i} = circshift(curves{i}, lag);
end
end


% Plots per-participant mean±std surfboard sensor curves, optionally overlaying all trials.
function plotParticipantSensorSummary(sensorSummarySeries, meanField, stdField, resName, plotTitle, yUnit, trialField, showAllTrials, showOverallSummary)
if nargin < 7
    trialField = '';
end
if nargin < 8
    showAllTrials = false;
end
if nargin < 9
    showOverallSummary = false;
end

validMask = arrayfun(@(series) ~isempty(series.(meanField)), sensorSummarySeries);
if ~any(validMask)
    fprintf('No surfboard data available for %s.\n', plotTitle);
    return;
end

plotSeries = sensorSummarySeries(validMask);
fig = figure('Color', 'w', 'Units', 'centimeters');
fig.Position = [2, 2, 16, 10];
ax = axes(fig);
hold(ax, 'on');

legendHandles = gobjects(numel(plotSeries), 1);
legendLabels = cell(numel(plotSeries), 1);
legendCount = 0;

[overallMeanCurve, overallStdCurve] = summarizeOverallTrialCurves(plotSeries, trialField);
showOverallBand = showOverallSummary && ~isempty(overallMeanCurve);
overallColor = [0.15, 0.15, 0.15];
if showOverallBand
    xOverall = linspace(0, 100, numel(overallMeanCurve));
    if ~isempty(overallStdCurve)
        drawSignalBand(ax, xOverall, overallMeanCurve, overallStdCurve, overallColor);
    end
end

for iSeries = 1:numel(plotSeries)
    meanCurve = plotSeries(iSeries).(meanField);
    stdCurve = plotSeries(iSeries).(stdField);
    style = getWavePoolParticipantStyle(plotSeries(iSeries).label);
    color = style.color;

    if showAllTrials && ~isempty(trialField)
        trialCurves = plotSeries(iSeries).(trialField);
        trialColor = lightenColor(color, 0.55);
        for iTrial = 1:numel(trialCurves)
            currentTrial = trialCurves{iTrial};
            if isempty(currentTrial)
                continue;
            end
            xTrial = linspace(0, 100, numel(currentTrial));
            plot(ax, xTrial, currentTrial, 'Color', trialColor, 'LineWidth', 0.8, 'HandleVisibility', 'off');
        end
    elseif plotSeries(iSeries).nFiles > 1 && ~isempty(stdCurve)
        xValues = linspace(0, 100, numel(meanCurve));
        drawSignalBand(ax, xValues, meanCurve, stdCurve, color);
    end

    xValues = linspace(0, 100, numel(meanCurve));
    legendCount = legendCount + 1;
    legendHandles(legendCount) = plot(ax, xValues, meanCurve, 'Color', color, 'LineWidth', 1.5);
    legendLabels{legendCount} = plotSeries(iSeries).label;
end

if showOverallBand
    legendCount = legendCount + 1;
    legendHandles(legendCount) = plot(ax, xOverall, overallMeanCurve, 'Color', overallColor, 'LineWidth', 2.0, 'LineStyle', '-.');
    legendLabels{legendCount} = 'All trials mean';
end

title(ax, plotTitle, 'FontSize', 10, 'FontWeight', 'bold');
xlabel(ax, 'Bottom turn duration (%)', 'FontSize', 9);
ylabel(ax, sprintf('%s (%s)', plotTitle, yUnit), 'FontSize', 9);
grid(ax, 'on');
ax.Box = 'off';
ax.TickDir = 'out';
ax.LineWidth = 0.5;
legend(ax, legendHandles(1:legendCount), legendLabels(1:legendCount), 'Location', 'best', 'Box', 'off');

warningState = warning('query', 'MATLAB:print:ContentTypeImageSuggested');
warning('off', 'MATLAB:print:ContentTypeImageSuggested');
warningCleanup = onCleanup(@() warning(warningState));
%exportgraphics(fig, fullfile(scriptDir, [resName, '.pdf']), 'ContentType', 'vector', 'Resolution', 600);
fprintf('Figure saved successfully as %s.pdf at 600 DPI.\n', resName);
end


% Returns an empty sensor-summary struct template.
function sensorSummary = createEmptySensorSummary()
sensorSummary = struct( ...
    'name', '', ...
    'label', '', ...
    'nFiles', 0, ...
    'flowMean', [], ...
    'flowStd', [], ...
    'flowTrials', {{}}, ...
    'velocityMean', [], ...
    'velocityStd', [], ...
    'velocityTrials', {{}});
end


% Computes an overall mean/std curve across all participants' trials.
function [overallMeanCurve, overallStdCurve] = summarizeOverallTrialCurves(sensorSummarySeries, trialField)
overallMeanCurve = [];
overallStdCurve = [];
if isempty(trialField)
    return;
end

allTrialCurves = {};
for iSeries = 1:numel(sensorSummarySeries)
    if ~isfield(sensorSummarySeries(iSeries), trialField)
        continue;
    end

    trialCurves = sensorSummarySeries(iSeries).(trialField);
    if isempty(trialCurves)
        continue;
    end

    for iTrial = 1:numel(trialCurves)
        if isempty(trialCurves{iTrial})
            continue;
        end
        allTrialCurves{end + 1, 1} = trialCurves{iTrial}; %#ok<AGROW>
    end
end

[overallMeanCurve, overallStdCurve] = summarizeCurveSet(allTrialCurves);
end


% Checks that every participant group has a matching row in participantMetadata.
function validateParticipantMetadata(participantGroups, participantMetadata)
groupIds = string({participantGroups.name}).';
metadataIds = string(participantMetadata.participantId);
missingIds = setdiff(groupIds, metadataIds);

if ~isempty(missingIds)
    error('plotData:MissingParticipantMetadata', 'Missing participant metadata for: %s', strjoin(cellstr(missingIds), ', '));
end
end


% Looks up the metadata row for one participant.
function metadataRow = getParticipantMetadataRow(participantMetadata, participantId)
metadataMask = string(participantMetadata.participantId) == string(participantId);
if ~any(metadataMask)
    error('plotData:UnknownParticipant', 'No metadata entry found for %s.', participantId);
end

metadataRow = participantMetadata(find(metadataMask, 1, 'first'), :);
end


% Extracts and trims the simulated surfboard contact-force signals from a Result object.
function modeledSignals = extractModeledBoardForceSignals(resultObj, trialTrimConfig)
settings = createPlotSettings(resultObj);
currentTable = resultObj.problem.extractData(resultObj.X, settings);
grfTable = currentTable(strcmp(currentTable.type, 'GRF'), {'name', 'unit', 'sim'});

grfXRight = getSignalFromTable(grfTable, 'GRF_x_r');
grfYRight = getSignalFromTable(grfTable, 'GRF_y_r');
grfZRight = getSignalFromTable(grfTable, 'GRF_z_r');
grfXLeft = getSignalFromTable(grfTable, 'GRF_x_l');
grfYLeft = getSignalFromTable(grfTable, 'GRF_y_l');
grfZLeft = getSignalFromTable(grfTable, 'GRF_z_l');

grfXRight = trimCurveSamples(grfXRight, trialTrimConfig);
grfYRight = trimCurveSamples(grfYRight, trialTrimConfig);
grfZRight = trimCurveSamples(grfZRight, trialTrimConfig);
grfXLeft = trimCurveSamples(grfXLeft, trialTrimConfig);
grfYLeft = trimCurveSamples(grfYLeft, trialTrimConfig);
grfZLeft = trimCurveSamples(grfZLeft, trialTrimConfig);

targetLength = max([numel(grfXRight), numel(grfYRight), numel(grfZRight), numel(grfXLeft), numel(grfYLeft), numel(grfZLeft)]);
grfXRight = resampleCurveToLength(grfXRight, targetLength);
grfYRight = resampleCurveToLength(grfYRight, targetLength);
grfZRight = resampleCurveToLength(grfZRight, targetLength);
grfXLeft = resampleCurveToLength(grfXLeft, targetLength);
grfYLeft = resampleCurveToLength(grfYLeft, targetLength);
grfZLeft = resampleCurveToLength(grfZLeft, targetLength);

grfXTotal = grfXRight + grfXLeft;
grfYTotal = grfYRight + grfYLeft;
grfZTotal = grfZRight + grfZLeft;

modeledSignals = struct();
modeledSignals.resultant = sqrt(grfXTotal .^ 2 + grfYTotal .^ 2 + grfZTotal .^ 2);
modeledSignals.vertical = grfYTotal;
modeledSignals.grfYTotal = grfYTotal;
modeledSignals.unit = string(grfTable.unit{1});
end


% Retrieves a named column from dataTable as a plain numeric vector.
function signal = getSignalFromTable(dataTable, signalName)
signal = [];
signalMask = strcmp(dataTable.name, signalName);
if ~any(signalMask)
    return;
end

signal = dataTable.sim{find(signalMask, 1, 'first')};
signal = signal(:);
end


% Finds the raw surfboard sensor file matching a given result/trial.
function surfboardFile = lookupSurfboardFile(participantId, resultFile, flowConfig)
resultIdentifiers = parseFileIdentifiers(resultFile, participantId);
candidateFiles = {};

for iRoot = 1:numel(flowConfig.searchRoots)
    rootDir = flowConfig.searchRoots{iRoot};
    candidateFiles = [candidateFiles; listSurfboardCandidates(rootDir, participantId)]; %#ok<AGROW>
end

candidateFiles = unique(candidateFiles, 'stable');
if isempty(candidateFiles)
    surfboardFile = '';
    return;
end

candidateScores = nan(numel(candidateFiles), 1);
for iCandidate = 1:numel(candidateFiles)
    candidateScores(iCandidate) = scoreSurfboardCandidate(candidateFiles{iCandidate}, resultIdentifiers, participantId);
end

[bestScore, bestIdx] = max(candidateScores);
if isempty(bestScore) || isinf(bestScore) || bestScore <= 0
    surfboardFile = '';
    return;
end

bestMask = candidateScores == bestScore;
if nnz(bestMask) > 1
    tieCandidates = candidateFiles(bestMask);
    tieNames = string(tieCandidates);
    [~, tieOrder] = sort(strlength(tieNames));
    surfboardFile = tieCandidates{tieOrder(1)};
else
    surfboardFile = candidateFiles{bestIdx};
end
end


% Lists candidate surfboard sensor files for a participant under rootDir.
function candidateFiles = listSurfboardCandidates(rootDir, participantId)
candidateFiles = {};
if exist(rootDir, 'dir') ~= 7
    return;
end

participantDir = fullfile(rootDir, participantId);
searchDirs = {participantDir, rootDir};
for iDir = 1:numel(searchDirs)
    currentDir = searchDirs{iDir};
    if exist(currentDir, 'dir') ~= 7
        continue;
    end

    fileInfo = dir(fullfile(currentDir, '*surfboard*.mat'));
    for iFile = 1:numel(fileInfo)
        candidateFiles{end + 1, 1} = fullfile(fileInfo(iFile).folder, fileInfo(iFile).name); %#ok<AGROW>
    end
end
end


% Scores how well a candidate file's identifiers match the target trial.
function score = scoreSurfboardCandidate(candidateFile, resultIdentifiers, participantId)
candidateIdentifiers = parseFileIdentifiers(candidateFile, participantId);
score = 0;

if strlength(candidateIdentifiers.participant) > 0 && strlength(resultIdentifiers.participant) > 0
    if candidateIdentifiers.participant ~= resultIdentifiers.participant
        score = -Inf;
        return;
    end
    score = score + 100;
elseif contains(lower(candidateFile), lower(participantId))
    score = score + 80;
end

if strlength(candidateIdentifiers.trial) > 0 && strlength(resultIdentifiers.trial) > 0
    if candidateIdentifiers.trial == resultIdentifiers.trial
        score = score + 25;
    else
        score = score - 10;
    end
end

if strlength(candidateIdentifiers.session) > 0 && strlength(resultIdentifiers.session) > 0
    if candidateIdentifiers.session == resultIdentifiers.session
        score = score + 5;
    else
        score = score - 1;
    end
end
end


% Extracts participant/session/trial identifiers from a filename.
function identifiers = parseFileIdentifiers(filePath, fallbackParticipantId)
[~, fileName, ~] = fileparts(filePath);
fileName = lower(string(fileName));

identifiers = struct();
identifiers.participant = extractNumericIdentifier(fileName, '(?:par|participant)[^0-9]*(\d+)');
identifiers.session = extractNumericIdentifier(fileName, '(?:ses|session)[^0-9]*(\d+)');
identifiers.trial = extractNumericIdentifier(fileName, 'trial[^0-9]*(\d+)');

if strlength(identifiers.participant) == 0 && nargin > 1 && ~isempty(fallbackParticipantId)
    identifiers.participant = extractNumericIdentifier(lower(string(fallbackParticipantId)), '(?:par|participant)[^0-9]*(\d+)');
end
end


% Extracts the first numeric match of pattern from textValue.
function identifier = extractNumericIdentifier(textValue, pattern)
identifier = "";
tokens = regexp(char(textValue), pattern, 'tokens', 'once');
if isempty(tokens)
    return;
end

identifier = string(str2double(tokens{1}));
end


% Loads the flow and velocity signal columns from a surfboard sensor file.
function [flowSignal, velocitySignal] = loadSurfboardSignals(surfboardFile, flowConfig)
flowSignal = [];
velocitySignal = [];
if isempty(surfboardFile)
    return;
end

data = load(surfboardFile);
if ~isfield(data, 'dataStruct') || ~isfield(data.dataStruct, 'surfboard')
    return;
end

surfboardStruct = data.dataStruct.surfboard;

if isfield(surfboardStruct, 'FFS') && ~isempty(surfboardStruct.FFS) && size(surfboardStruct.FFS, 2) >= flowConfig.signalColumn
    flowSignal = double(surfboardStruct.FFS(:, flowConfig.signalColumn));
    flowSignal = flowSignal(:) * flowConfig.signalScale;
    flowSignal = cleanSignal(flowSignal);
    flowSignal = trimCurveSamples(flowSignal, flowConfig.trimConfig);

    flowSignal = flowSignal .^ 2;
end

if isfield(surfboardStruct, 'velocity') && ~isempty(surfboardStruct.velocity)
    velocitySignal = double(surfboardStruct.velocity(:));
    velocitySignal = cleanSignal(velocitySignal);
    velocitySignal = trimCurveSamples(velocitySignal, flowConfig.trimConfig);
end
end


% Removes NaN/outlier artifacts from a raw sensor signal.
function signal = cleanSignal(signal)
signal = signal(:);
if isempty(signal)
    return;
end

if all(isnan(signal))
    signal = [];
    return;
end

if any(isnan(signal))
    signal = fillmissing(signal, 'linear', 'EndValues', 'nearest');
end
end


% Pearson correlation between two waveforms.
function pearson = calculateWaveformPearson(x, y)
[xAligned, yAligned] = alignCurvesForComparison(x, y);
pearson = calculatePearsonSafe(xAligned, yAligned);
end


% RMSE between z-scored versions of x and y.
function rmseZ = calculateStandardizedRMSE(x, y)
[xAligned, yAligned] = alignCurvesForComparison(x, y);
if isConstantSignal(xAligned) && isConstantSignal(yAligned)
    rmseZ = 0;
    return;
end

if isConstantSignal(xAligned) || isConstantSignal(yAligned)
    rmseZ = NaN;
    return;
end

rmseZ = calculateRMSE(standardizeSignal(xAligned), standardizeSignal(yAligned));
end


% Z-scores a signal (zero mean, unit std).
function standardizedSignal = standardizeSignal(signal)
signal = signal(:);
signalMean = mean(signal, 'omitnan');
signalStd = std(signal, 0, 'omitnan');
if signalStd < eps
    standardizedSignal = signal - signalMean;
    return;
end

standardizedSignal = (signal - signalMean) ./ signalStd;
end


% Finds the lag (within +-maxLagFraction of length) and correlation that best aligns x to y.
function [bestLagSamples, bestLagPercent, maxCorrelation] = computeCrossCorrelationMetrics(x, y, maxLagFraction)
[xAligned, yAligned] = alignCurvesForComparison(x, y);
if isConstantSignal(xAligned) || isConstantSignal(yAligned)
    bestLagSamples = NaN;
    bestLagPercent = NaN;
    maxCorrelation = NaN;
    return;
end

maxLag = max(1, round(numel(xAligned) * maxLagFraction));
[correlationSeries, lags] = xcorr(standardizeSignal(xAligned), standardizeSignal(yAligned), maxLag, 'coeff');
[maxCorrelation, bestIdx] = max(correlationSeries);
bestLagSamples = lags(bestIdx);
bestLagPercent = 100 * bestLagSamples / numel(xAligned);
end


% Computes the sample/percent lag between the peaks of x and y.
function [peakLagSamples, peakLagPercent] = computePeakLagMetrics(x, y)
[xAligned, yAligned] = alignCurvesForComparison(x, y);
if isempty(xAligned) || isempty(yAligned) || all(~isfinite(xAligned)) || all(~isfinite(yAligned))
    peakLagSamples = NaN;
    peakLagPercent = NaN;
    return;
end

[~, xPeakIdx] = max(xAligned, [], 'omitnan');
[~, yPeakIdx] = max(yAligned, [], 'omitnan');
peakLagSamples = xPeakIdx - yPeakIdx;
peakLagPercent = 100 * peakLagSamples / max(numel(xAligned), 1);
end


% Strips left/right suffixes from primaryAngleNames to get base joint names.
function baseAngleNames = getPrimaryAngleBaseNames(primaryAngleNames)
angleNames = string(primaryAngleNames(:));
baseAngleNames = regexprep(angleNames, '_(r|l)$', '');
baseAngleNames = unique(cellstr(baseAngleNames), 'stable');
end


% Retrieves the mean curve for a joint signal on the correct (front/rear) foot based on stance.
function curve = getFootSignalCurve(plotTable, participantSeries, signalType, baseSignalName, stance, footRole)
side = inferFootSide(stance, footRole);
signalName = sprintf('%s_%s', baseSignalName, side);
signalMask = strcmp(plotTable.type, signalType) & strcmp(plotTable.name, signalName);
if ~any(signalMask)
    curve = [];
    return;
end

curve = participantSeries.simMean{find(signalMask, 1, 'first')};
end


% Maps a stance (regular/goofy) and footRole (front/rear) to a left/right side label.
function side = inferFootSide(stance, footRole)
stance = lower(string(stance));
footRole = lower(string(footRole));

if footRole == "front"
    if stance == "goofy"
        side = 'r';
    else
        side = 'l';
    end
else
    if stance == "goofy"
        side = 'l';
    else
        side = 'r';
    end
end
end


% Regroups bilateral signals (_r/_l) by functional leg according to each
% participant's stance, using the same mapping as inferFootSide (regular:
% front = left; goofy: front = right). Rows keep their positions in
% plotTable (each _r row becomes <base>_front, each _l row <base>_rear), so
% figure layouts are unchanged; non-bilateral signals are kept as they are.
function [legPlotTable, legSeries] = remapSeriesToFrontRear(plotTable, participantSeries, participantMetadata)
names = string(plotTable.name);
types = string(plotTable.type);
nRows = height(plotTable);
baseNames = strings(nRows, 1);
legRoles  = strings(nRows, 1);
newNames  = names;
for iRow = 1:nRows
    tok = regexp(char(names(iRow)), '^(.*)_(r|l)$', 'tokens', 'once');
    if isempty(tok)
        continue;
    end
    baseNames(iRow) = string(tok{1});
    if tok{2} == "r"
        legRoles(iRow) = "front";
    else
        legRoles(iRow) = "rear";
    end
    newNames(iRow) = baseNames(iRow) + "_" + legRoles(iRow);
end

legPlotTable = plotTable;
legPlotTable.name = cellstr(newNames);
legSeries = participantSeries;
seriesFields = {'simMean', 'simStd', 'simTrials', 'poseMean', 'poseStd', 'poseTrials'};
lateralRows = find(legRoles ~= "").';

for iParticipant = 1:numel(participantSeries)
    stance = getParticipantStance(participantSeries(iParticipant), participantMetadata);
    for iRow = lateralRows
        side = inferFootSide(stance, legRoles(iRow));
        sourceRow = find(types == types(iRow) & names == baseNames(iRow) + "_" + side, 1, 'first');
        for iField = 1:numel(seriesFields)
            fieldName = seriesFields{iField};
            if isempty(sourceRow)
                legSeries(iParticipant).(fieldName){iRow} = [];
            else
                legSeries(iParticipant).(fieldName){iRow} = participantSeries(iParticipant).(fieldName){sourceRow};
            end
        end
    end
end
end


% Stance ("regular"/"goofy") of one participant series, from participantMetadata
% (matched on series.name = participantId) or, as a fallback, from its label.
function stance = getParticipantStance(series, participantMetadata)
stance = "";
if ~isempty(participantMetadata) && isfield(series, 'name') && ~isempty(series.name)
    hit = find(string(participantMetadata.participantId) == string(series.name), 1, 'first');
    if ~isempty(hit)
        stance = lower(string(participantMetadata.stance(hit)));
    end
end
if stance == ""
    label = lower(string(series.label));
    if contains(label, "goofy")
        stance = "goofy";
    elseif contains(label, "regular")
        stance = "regular";
    end
end
if ~ismember(stance, ["regular", "goofy"])
    error('plotSurfData:UnknownStance', 'Stance of participant "%s" is unknown.', string(series.label));
end
end


% Peak absolute value of curve, NaN-safe.
function peakValue = calculatePeakAbsSafe(curve)
if isempty(curve)
    peakValue = NaN;
    return;
end

peakValue = max(abs(curve), [], 'omitnan');
end


% Range (max-min) of curve, NaN-safe.
function rangeValue = calculateRangeSafe(curve)
if isempty(curve)
    rangeValue = NaN;
    return;
end

rangeValue = max(curve, [], 'omitnan') - min(curve, [], 'omitnan');
end


% (compareIndependentSamples, shouldUseParametricTest, calculateCohensD and
%  interpretCohensD were removed in October 2026: the bottom-turn comparison
%  is now descriptive only, see compareTurnDirections and
%  analyzePeakActivationsAndMoments.)


% Fits a proportional-bias regression slope between paired sim/pose values.
function [slope, pValue] = calculateProportionalBiasSlope(simAligned, poseAligned)
meanSignal = 0.5 * (simAligned(:) + poseAligned(:));
diffSignal = simAligned(:) - poseAligned(:);
validMask = isfinite(meanSignal) & isfinite(diffSignal);
meanSignal = meanSignal(validMask);
diffSignal = diffSignal(validMask);

if numel(meanSignal) < 3
    slope = NaN;
    pValue = NaN;
    return;
end

[slope, ~, pValue] = calculateLinearTrendPValue(meanSignal, diffSignal);
end


% Linear regression slope, intercept and p-value for y vs x.
function [slope, intercept, pValue] = calculateLinearTrendPValue(x, y)
x = x(:);
y = y(:);
validMask = isfinite(x) & isfinite(y);
x = x(validMask);
y = y(validMask);

if numel(x) < 3
    slope = NaN;
    intercept = NaN;
    pValue = NaN;
    return;
end

xCentered = x - mean(x);
sxx = sum(xCentered .^ 2);
if sxx < eps
    slope = NaN;
    intercept = mean(y, 'omitnan');
    pValue = NaN;
    return;
end

slope = sum(xCentered .* (y - mean(y))) / sxx;
intercept = mean(y) - slope * mean(x);
residuals = y - (intercept + slope * x);
dof = numel(x) - 2;
if dof < 1
    pValue = NaN;
    return;
end

mse = sum(residuals .^ 2) / dof;
if mse < eps
    if abs(slope) < eps
        pValue = 1;
    else
        pValue = 0;
    end
    return;
end

seSlope = sqrt(mse / sxx);
tStat = slope / seSlope;
pValue = twoTailedTPValue(tStat, dof);
end


% Welch's unequal-variance two-sample t-test p-value.
function pValue = calculateWelchTTestPValue(x, y)
x = x(:);
y = y(:);
nX = numel(x);
nY = numel(y);
meanDiff = mean(x) - mean(y);
varX = var(x, 0);
varY = var(y, 0);
denominator = sqrt(varX / nX + varY / nY);

if denominator < eps
    if abs(meanDiff) < eps
        pValue = 1;
    else
        pValue = 0;
    end
    return;
end

tStat = meanDiff / denominator;
dfNumerator = (varX / nX + varY / nY) ^ 2;
dfDenominator = 0;
if nX > 1
    dfDenominator = dfDenominator + ((varX / nX) ^ 2) / (nX - 1);
end
if nY > 1
    dfDenominator = dfDenominator + ((varY / nY) ^ 2) / (nY - 1);
end
if dfDenominator < eps
    pValue = NaN;
    return;
end

degreesOfFreedom = dfNumerator / dfDenominator;
pValue = twoTailedTPValue(tStat, degreesOfFreedom);
end


% Toolbox-free two-sided Mann-Whitney U test p-value.
function pValue = calculateMannWhitneyPValue(x, y)
x = x(:);
y = y(:);
nX = numel(x);
nY = numel(y);
combined = [x; y];
ranks = calculateAverageRanks(combined);
rankX = sum(ranks(1:nX));
uX = rankX - nX * (nX + 1) / 2;
uStatistic = min(uX, nX * nY - uX);
meanU = nX * nY / 2;

tieCounts = countTies(combined);
tieCorrection = 1;
nTotal = nX + nY;
if nTotal > 1
    tieCorrection = 1 - sum(tieCounts .^ 3 - tieCounts) / (nTotal ^ 3 - nTotal);
end

sigmaU = sqrt(nX * nY * (nTotal + 1) * tieCorrection / 12);
if sigmaU < eps
    if abs(uStatistic - meanU) < eps
        pValue = 1;
    else
        pValue = 0;
    end
    return;
end

continuity = 0.5 * sign(uStatistic - meanU);
zScore = (uStatistic - meanU - continuity) / sigmaU;
pValue = twoTailedNormalPValue(zScore);
end


% Assigns average ranks to values, handling ties.
function ranks = calculateAverageRanks(values)
[sortedValues, sortIdx] = sort(values(:), 'ascend');
ranks = zeros(size(values(:)));
startIdx = 1;

while startIdx <= numel(sortedValues)
    endIdx = startIdx;
    while endIdx < numel(sortedValues) && sortedValues(endIdx + 1) == sortedValues(startIdx)
        endIdx = endIdx + 1;
    end

    averageRank = mean(startIdx:endIdx);
    ranks(sortIdx(startIdx:endIdx)) = averageRank;
    startIdx = endIdx + 1;
end
end


% Counts the size of each tied group in values.
function tieCounts = countTies(values)
[uniqueValues, ~, tieIdx] = unique(values(:));
tieCounts = accumarray(tieIdx, 1, [numel(uniqueValues), 1]);
tieCounts = tieCounts(tieCounts > 1);
end


% Jarque-Bera normality test p-value.
function pValue = calculateJarqueBeraPValue(values)
values = values(:);
values = values(isfinite(values));
if numel(values) < 3
    pValue = NaN;
    return;
end

values = values - mean(values);
sampleStd = std(values, 0);
if sampleStd < eps
    pValue = 1;
    return;
end

zScores = values / sampleStd;
skewnessValue = mean(zScores .^ 3);
kurtosisValue = mean(zScores .^ 4);
jbStatistic = numel(values) / 6 * (skewnessValue ^ 2 + 0.25 * (kurtosisValue - 3) ^ 2);
pValue = 1 - gammainc(jbStatistic / 2, 1, 'lower');
end


% Two-tailed p-value from a t-statistic.
function pValue = twoTailedTPValue(tStat, degreesOfFreedom)
if ~isfinite(tStat) || ~isfinite(degreesOfFreedom) || degreesOfFreedom <= 0
    pValue = NaN;
    return;
end

if isinf(tStat)
    pValue = 0;
    return;
end

xValue = degreesOfFreedom / (degreesOfFreedom + tStat ^ 2);
pValue = betainc(xValue, degreesOfFreedom / 2, 0.5);
pValue = min(max(pValue, 0), 1);
end


% Two-tailed p-value from a standard normal z-score.
function pValue = twoTailedNormalPValue(zScore)
if ~isfinite(zScore)
    pValue = NaN;
    return;
end

pValue = erfc(abs(zScore) / sqrt(2));
pValue = min(max(pValue, 0), 1);
end


% Looks up the display unit string for a named metric.
function unit = inferMetricUnit(metricName)
metricName = string(metricName);

if contains(metricName, "Velocity", 'IgnoreCase', true)
    unit = 'm/s';
elseif contains(metricName, "FlowProxy", 'IgnoreCase', true)
    unit = 'a.u.';
elseif contains(metricName, "LagPercent", 'IgnoreCase', true)
    unit = '%';
elseif contains(metricName, "LagSamples", 'IgnoreCase', true)
    unit = 'samples';
elseif contains(metricName, "Pearson", 'IgnoreCase', true) || contains(metricName, "RMSEz", 'IgnoreCase', true) || contains(metricName, "XCorr", 'IgnoreCase', true)
    unit = 'unitless';
elseif contains(metricName, "BW", 'IgnoreCase', true)
    unit = 'BW';
elseif contains(metricName, "Moment", 'IgnoreCase', true)
    unit = 'Nm';
elseif contains(metricName, "Angle", 'IgnoreCase', true)
    unit = 'deg';
else
    unit = '';
end
end


% Draws a shaded mean±std band on axes ax.
function drawSignalBand(ax, xValues, meanCurve, stdCurve, color)
xValues = xValues(:).';
yUpper = (meanCurve(:) + stdCurve(:)).';
yLower = (meanCurve(:) - stdCurve(:)).';
fill(ax, [xValues, fliplr(xValues)], [yUpper, fliplr(yLower)], color, ...
    'FaceAlpha', 0.12, ...
    'EdgeColor', 'none', ...
    'HandleVisibility', 'off');
end


% Blends an RGB color toward white by blendFactor.
function lighterColor = lightenColor(color, blendFactor)
blendFactor = max(0, min(1, blendFactor));
lighterColor = color + (1 - color) * blendFactor;
end


% Loads pose-estimation (PE) reference curves and cross-correlation-aligns them into participantSeries.
function participantSeries = loadPEDataIntoSeries(participantSeries, group, plotTable, peDataRoot, maxLagFraction, trialTrimConfig)
% Loads PE .mat files for a participant group, aligns each trial to the
% simulation mean via cross-correlation, then computes mean ± SD.
if nargin < 5
    maxLagFraction = 0.25;
end

peDir = fullfile(peDataRoot, group.name);
if exist(peDir, 'dir') ~= 7
    fprintf('  [PE] No PE folder found for %s, skipping.\n', group.name);
    return;
end

peFiles = dir(fullfile(peDir, '*.mat'));
if isempty(peFiles)
    fprintf('  [PE] No PE files found for %s, skipping.\n', group.name);
    return;
end

nRows   = height(plotTable);
% Collect raw PE curves per signal across all PE files
peCurvesByRow = cell(nRows, 1);

for iFile = 1:numel(peFiles)
    filePath = fullfile(peFiles(iFile).folder, peFiles(iFile).name);
    try
        data = load(filePath);
    catch
        fprintf('  [PE] Could not load %s, skipping.\n', peFiles(iFile).name);
        continue;
    end

    if ~isfield(data, 'dataStruct') || ~isfield(data.dataStruct, 'variables')
        continue;
    end

    peTable = data.dataStruct.variables;
    peNames = string(peTable.name);

    for iRow = 1:nRows
        if ~strcmp(plotTable.type{iRow}, 'angle')
            continue;  % PE only provides angles
        end

        signalName = string(plotTable.name{iRow});
        idx = find(peNames == signalName, 1, 'first');
        if isempty(idx)
            continue;
        end

        rawCurve = peTable.mean{idx};
        if isempty(rawCurve)
            continue;
        end

        % Convert rad -> deg to match simulation units
        peUnit = strtrim(string(peTable.unit{idx}));
        if peUnit == "rad"
            rawCurve = rawCurve * (180 / pi);
        end

        rawCurve = trimCurveSamples(rawCurve, trialTrimConfig);
        peCurvesByRow{iRow} = appendCurve(peCurvesByRow{iRow}, rawCurve(:));
    end
end

% For each signal: align each PE trial to the sim mean via xcorr, then summarize
for iRow = 1:nRows
    if isempty(peCurvesByRow{iRow})
        continue;
    end

    simRef = participantSeries.simMean{iRow};  % use sim mean as reference
    alignedCurves = alignCurveSetByXCorr(peCurvesByRow{iRow}, simRef, maxLagFraction);

    [participantSeries.poseMean{iRow}, participantSeries.poseStd{iRow}] = ...
        summarizeCurveSet(alignedCurves);
    participantSeries.poseTrials{iRow} = normalizeTrialSet(alignedCurves);
end
end


% Cross-correlation-aligns every curve in curveSet to a reference curve.
function alignedCurves = alignCurveSetByXCorr(curveSet, reference, maxLagFraction)
% Shifts each curve in curveSet to maximise cross-correlation with reference.
% If reference is empty, curves are returned as-is.
alignedCurves = curveSet;

if isempty(reference) || numel(curveSet) < 1
    return;
end

targetLen = numel(reference);
maxLag    = max(1, round(targetLen * maxLagFraction));

for iCurve = 1:numel(curveSet)
    curve = curveSet{iCurve}(:);
    if isempty(curve)
        continue;
    end

    % Resample both to same length for xcorr
    curveSampled = resampleCurveToLength(curve, targetLen);
    refSampled   = reference(:);

    % Only correlate if neither is constant
    if max(curveSampled) - min(curveSampled) < eps || ...
            max(refSampled)   - min(refSampled)   < eps
        alignedCurves{iCurve} = curveSampled;
        continue;
    end

    [xc, lags] = xcorr( ...
        curveSampled - mean(curveSampled), ...
        refSampled   - mean(refSampled), ...
        maxLag, 'coeff');

    [~, bestIdx] = max(xc);
    bestLag      = lags(bestIdx);   % positive = curve leads reference

    % Apply circular shift then resample back to targetLen
    shifted = circshift(curveSampled, -bestLag);
    alignedCurves{iCurve} = shifted;
end
end


% Generates Bland-Altman agreement plots between pose and simulated signals.
function plotPoseBlandAltmanSummary(sampleTable, outputDir, resName)
% Create separate Bland-Altman plots for each hip and knee angle.
if isempty(sampleTable)
    fprintf('No Bland-Altman samples available for %s.\n', resName);
    return;
end

groupKeys = unique(strcat(sampleTable.signalName, " | ", sampleTable.unit), 'stable');
numGroups = numel(groupKeys);
numCols = min(3, max(1, ceil(sqrt(numGroups))));
numRows = ceil(numGroups / numCols);

fig = figure('Color', 'w', 'Units', 'centimeters');
fig.Position = [2, 2, 18, max(8, 5.5 * numRows)];

tl = tiledlayout(numRows, numCols, 'TileSpacing', 'compact', 'Padding', 'compact');
participantLabels = unique(sampleTable.participant, 'stable');
legendHandles = gobjects(numel(participantLabels), 1);
legendNames = cell(numel(participantLabels), 1);
legendAxis = [];

for iGroup = 1:numGroups
    currentKey = groupKeys(iGroup);
    groupMask = strcat(sampleTable.signalName, " | ", sampleTable.unit) == currentKey;
    currentTable = sampleTable(groupMask, :);
    ax = nexttile(tl);
    hold(ax, 'on');
    if isempty(legendAxis)
        legendAxis = ax;
    end

    for iParticipant = 1:numel(participantLabels)
        participantMask = currentTable.participant == participantLabels(iParticipant);
        if ~any(participantMask)
            continue;
        end

        style = getWavePoolParticipantStyle(participantLabels(iParticipant));
        scatterHandle = scatter(ax, currentTable.MethodMean(participantMask), currentTable.MethodDifference(participantMask), 14, ...
            style.color, 'filled', 'MarkerFaceAlpha', 0.40, 'MarkerEdgeAlpha', 0.12);
        if ~isgraphics(legendHandles(iParticipant))
            legendHandles(iParticipant) = scatterHandle;
            legendNames{iParticipant} = char(style.label);
        end

        participantBias = mean(currentTable.MethodDifference(participantMask), 'omitnan');
        participantDiffStd = std(currentTable.MethodDifference(participantMask), 0, 'omitnan');
        participantLoALower = participantBias - 1.96 * participantDiffStd;
        participantLoAUpper = participantBias + 1.96 * participantDiffStd;
        yline(ax, participantBias, '-.', 'Color', style.color, 'LineWidth', 1.0, ...
            'HandleVisibility', 'off');
        yline(ax, participantLoALower, ':', 'Color', style.color, 'LineWidth', 0.9, ...
            'HandleVisibility', 'off');
        yline(ax, participantLoAUpper, ':', 'Color', style.color, 'LineWidth', 0.9, ...
            'HandleVisibility', 'off');
    end

    currentUnit = char(currentTable.unit(1));

    signalTitle = regexprep(char(currentTable.signalName(1)), '_front$', ' (front leg)');
    signalTitle = regexprep(signalTitle, '_rear$', ' (rear leg)');
    signalTitle = strrep(signalTitle, '_', ' ');
    title(ax, signalTitle, 'FontSize', 9, 'FontWeight', 'bold');
    xlabel(ax, sprintf('Mean of methods (%s)', currentUnit), 'FontSize', 8);
    ylabel(ax, sprintf('Simulation - pose (%s)', currentUnit), 'FontSize', 8);
    grid(ax, 'on');
    ax.Box = 'off';
    ax.TickDir = 'out';
   % ax.LineWidth = 0.5;
    ax.FontSize = 7;
    ax.FontName = 'Times New Roman';
    ax.FontWeight = 'bold';
end

validLegendMask = arrayfun(@isgraphics, legendHandles);
if ~isempty(legendAxis) && any(validLegendMask)
    lgd = legend(legendAxis, legendHandles(validLegendMask), legendNames(validLegendMask), ...
        'Location', 'southoutside', 'Orientation', 'horizontal', 'Box', 'off');
    lgd.Layout.Tile = 'south';
    lgd.FontName = 'Times New Roman';
    lgd.FontWeight = 'bold';
end

exportFigureVector(fig, fullfile(outputDir, [resName, '.pdf']));
end


% Plots scatter/regression summaries of modeled vs. sensor force parameters.
function plotForceFlowParameterMapping(kineticPerFileTable, outputDir, resName)
% Visualize peak modeled resultant force versus peak flow proxy per participant.
if isempty(kineticPerFileTable)
    fprintf('No force-flow mapping data available for %s.\n', resName);
    return;
end

validMask = kineticPerFileTable.hasFlowData & ...
    isfinite(kineticPerFileTable.PeakFlowProxy) & ...
    isfinite(kineticPerFileTable.PeakModeledResultantBW);
if ~any(validMask)
    fprintf('No valid force-flow mapping samples available for %s.\n', resName);
    return;
end

mappingTable = kineticPerFileTable(validMask, :);
participantIds = unique(mappingTable.participantId, 'stable');
fig = figure('Color', 'w', 'Units', 'centimeters');
numCols = min(2, max(1, numel(participantIds)));
numRows = ceil(numel(participantIds) / numCols);
fig.Position = [2, 2, 18, max(8, 6 * numRows)];
tl = tiledlayout(numRows, numCols, 'TileSpacing', 'compact', 'Padding', 'compact');

for iParticipant = 1:numel(participantIds)
    ax = nexttile(tl);
    hold(ax, 'on');
    participantMask = mappingTable.participantId == participantIds(iParticipant);
    xValues = mappingTable.PeakFlowProxy(participantMask);
    yValues = mappingTable.PeakModeledResultantBW(participantMask);
    style = getWavePoolParticipantStyle(mappingTable.participant(find(participantMask, 1, 'first')));
    scatter(ax, xValues, yValues, 42, style.color, 'filled', ...
        'MarkerFaceAlpha', 0.85, 'MarkerEdgeColor', 'none');

    if numel(xValues) >= 2 && (max(xValues) - min(xValues)) > eps
        regressionCoefficients = polyfit(xValues, yValues, 1);
        xFit = linspace(min(xValues), max(xValues), 100);
        yFit = polyval(regressionCoefficients, xFit);
        plot(ax, xFit, yFit, 'Color', [0.10, 0.10, 0.10], 'LineWidth', 1.3, 'HandleVisibility', 'off');
        correlationValue = calculatePearsonSafe(xValues, yValues);
        title(ax, sprintf('%s\nr = %.2f, slope = %.2f', char(mappingTable.participant(find(participantMask, 1, 'first'))), ...
            correlationValue, regressionCoefficients(1)), 'FontSize', 10, 'FontWeight', 'bold', 'FontName', 'Times New Roman');
    else
        title(ax, char(mappingTable.participant(find(participantMask, 1, 'first'))), ...
            'FontSize', 10, 'FontWeight', 'bold', 'FontName', 'Times New Roman');
    end

    xlabel(ax, 'Peak flow proxy (a.u.)', 'FontSize', 9, 'FontWeight', 'bold', 'FontName', 'Times New Roman');
    ylabel(ax, 'Peak modeled resultant force (BW)', 'FontSize', 9, 'FontWeight', 'bold', 'FontName', 'Times New Roman');
    grid(ax, 'on');
    ax.Box = 'off';
    ax.TickDir = 'out';
    ax.LineWidth = 0.5;
    ax.FontSize = 8;
    ax.FontName = 'Times New Roman';
    ax.FontWeight = 'bold';
end

exportFigureVector(fig, fullfile(outputDir, [resName, '.pdf']));
end


% Runs and plots an SPM-style continuous statistical comparison between modeled and sensor force waveforms.
function plotForceFlowContinuousSPM(waveformPairs, flowConfig, outputDir, resName, doPresentation)
% Plot time-dependent force-vs-sensor mean differences together with the
% point-wise SPM-style statistics derived from the file-wise differences.
% Colour coding matches the rest of the figures: model line uses the
% participant's style colour; sensor line uses a lightened version of the
% same colour with a dashed style.
if nargin < 5 
    doPresentation = 0;
end

if isempty(waveformPairs)
    fprintf('No force-flow waveform pairs available for %s.\n', resName);
    return;
end

participantIds = unique(waveformPairs.participantId, 'stable');
participantIds = participantIds(arrayfun(@(id) any(waveformPairs.participantId == id), participantIds));
signalConfig = struct( ...
    'modelField',  'yTotalModel', ...
    'sensorField', 'yTotalSensor', ...
    'diffField',   'yTotalDiff', ...
    'label',       '');%Vertical force (y_r + y_l) vs flow proxy');

fig = figure('Color', 'w', 'Units', 'centimeters');
fig.Position = [2, 2, 18, max(8, 5.8 * numel(participantIds))];
tl = tiledlayout(numel(participantIds), 1, 'TileSpacing', 'compact', 'Padding', 'compact');

% Collect one legend handle per participant (from whichever tile renders it)
legendModelHandles  = cell(numel(participantIds), 1);
legendSensorHandles = cell(numel(participantIds), 1);
legendLabels        = cell(numel(participantIds), 1);

for iParticipant = 1:numel(participantIds)
    participantMask = waveformPairs.participantId == participantIds(iParticipant);
    currentPairs    = waveformPairs(participantMask, :);

    % ── Participant style ────────────────────────────────────────────────
    participantLabel = char(currentPairs.participant(1));
    style      = getWavePoolParticipantStyle(participantLabel);
    modelColor = style.color;                        % e.g. blue / red / yellow
    % Sensor: same hue, lightened so the two traces are clearly distinct
    sensorColor = lightenColor(modelColor, 0.45);

    legendLabels{iParticipant} = participantLabel;

    [modelMatrix, sensorMatrix, diffMatrix] = buildPeakAlignedSPMMatrices( ...
        currentPairs, signalConfig, flowConfig.normalizedSamples);
    [status, ~, tStats, pValues, adjustedPValues, significantMask] = ...
        analyzeContinuousDifferenceMatrix(diffMatrix, flowConfig.significanceAlpha);

    ax = nexttile(tl);
    hold(ax, 'on');
    xPercent = linspace(0, 100, flowConfig.normalizedSamples);

    % ── Model mean ± SD ──────────────────────────────────────────────────
    if ~isempty(modelMatrix)
        modelMean = mean(modelMatrix, 2, 'omitnan');
        modelStd  = std(modelMatrix,  0, 2, 'omitnan');
        drawSignalBand(ax, xPercent, modelMean, modelStd, modelColor);
        hModel = plot(ax, xPercent, modelMean, ...
            'Color', modelColor, 'LineWidth', 1.7, 'LineStyle', '-');
        legendModelHandles{iParticipant} = hModel;
    end

    % ── Sensor mean ± SD ────────────────────────────────────────────────
    if ~isempty(sensorMatrix)
        sensorMean = mean(sensorMatrix, 2, 'omitnan');
        sensorStd  = std(sensorMatrix,  0, 2, 'omitnan');
        drawSignalBand(ax, xPercent, sensorMean, sensorStd, sensorColor);
        hSensor = plot(ax, xPercent, sensorMean, ...
            'Color', sensorColor, 'LineWidth', 1.7, 'LineStyle', '--');
        legendSensorHandles{iParticipant} = hSensor;
    end

    % ── SPM t-statistic on right axis ───────────────────────────────────
    yyaxis(ax, 'right');
    if strcmp(status, 'ok')
        % Corrected critical thresholds (two-tailed). FDR: t-value of the
        % largest p-value that passes Benjamini-Hochberg (only defined if at
        % least one time point is significant). RFT: spm1d paired t-test.
        % Bonferroni: alpha / number of time points.
        thresholdMode = "fdr";
        if isfield(flowConfig, 'fig6Threshold')
            thresholdMode = lower(string(flowConfig.fig6Threshold));
        end
        showFDR  = ismember(thresholdMode, ["fdr", "all"]);
        showRFT  = ismember(thresholdMode, ["rft", "all"]);
        showBonf = ismember(thresholdMode, ["bonferroni", "all"]);
        tFDR = NaN; tRFT = NaN; tBonf = NaN;
        if showFDR && any(significantMask)
            pCut  = max(pValues(significantMask));
            dfFDR = size(diffMatrix, 2) - 1;
            xCut  = betaincinv(pCut, dfFDR / 2, 0.5);
            tFDR  = sqrt(dfFDR * (1 - xCut) / xCut);
        end
        if showRFT || showBonf
            [tRFTAll, tBonfAll] = calculateCorrectedTThresholds(modelMatrix, sensorMatrix, ...
                flowConfig.significanceAlpha, flowConfig);
            if showRFT,  tRFT  = tRFTAll;  end
            if showBonf, tBonf = tBonfAll; end
        end
        fdrColor  = [0.75, 0.10, 0.10];
        rftColor  = [0.55, 0.10, 0.45];
        bonfColor = [0.85, 0.50, 0.10];
        maxAbsT  = max(abs(tStats), [], 'omitnan');
        yLimit   = max([maxAbsT, tFDR, tRFT, tBonf, 1], [], 'omitnan') * 1.15;
        ylim(ax, [-yLimit, yLimit]);
        shadeSignificantPhases(ax, xPercent, significantMask, [-yLimit, yLimit]);
        plot(ax, xPercent, tStats, ...
            'Color', [0.10, 0.10, 0.10], 'LineWidth', 1.2, ...
            'HandleVisibility', 'off');
        if isfinite(tFDR)
            yline(ax,  tFDR, '-', 'Color', fdrColor, 'LineWidth', 2.0, 'HandleVisibility', 'off');
            yline(ax, -tFDR, '-', 'Color', fdrColor, 'LineWidth', 2.0, 'HandleVisibility', 'off');
        end
        if isfinite(tRFT)
            yline(ax,  tRFT, '-.', 'Color', rftColor, 'LineWidth', 1.6, 'HandleVisibility', 'off');
            yline(ax, -tRFT, '-.', 'Color', rftColor, 'LineWidth', 1.6, 'HandleVisibility', 'off');
        end
        if isfinite(tBonf)
            yline(ax,  tBonf, '--', 'Color', bonfColor, 'LineWidth', 1.6, 'HandleVisibility', 'off');
            yline(ax, -tBonf, '--', 'Color', bonfColor, 'LineWidth', 1.6, 'HandleVisibility', 'off');
        end
    end
    yline(ax, 0, ':', 'Color', [0.35, 0.35, 0.35], 'HandleVisibility', 'off');

    % ── Axis labels & style ──────────────────────────────────────────────
    yyaxis(ax, 'left');
    title(ax, sprintf('%s\n%s', participantLabel, signalConfig.label), ...
        'FontSize', 10, 'FontWeight', 'bold', 'FontName', 'Times New Roman');
    xlabel(ax, 'Bottom turn duration (%)', ...
        'FontSize', 9, 'FontWeight', 'bold', 'FontName', 'Times New Roman');
    ylabel(ax, 'Standardized mean curve', ...
        'FontSize', 9, 'FontWeight', 'bold', 'FontName', 'Times New Roman');
    yyaxis(ax, 'right');
    ylabel(ax, 't-statistic', ...
        'FontSize', 9, 'FontWeight', 'bold', 'FontName', 'Times New Roman');
    ax.YAxis(1).Color = [0, 0, 0];
    ax.YAxis(2).Color = [0.10, 0.10, 0.10];
    grid(ax, 'on');
    ax.Box        = 'off';
    ax.TickDir    = 'out';
    ax.LineWidth  = 0.5;
    ax.FontSize   = 8;
    ax.FontName   = 'Times New Roman';
    if doPresentation == 1
        ax.FontName = 'Arial';
    end

    ax.FontWeight = 'bold';

    if strcmp(status, 'ok')
        yyaxis(ax, 'right');
        labelFont = {'FontSize', 8, 'FontName', 'Times New Roman', 'FontWeight', 'bold'};
        if showFDR
            if isfinite(tFDR)
                text(ax, 99, tFDR, sprintf('FDR t* = %.2f', tFDR), ...
                    'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', ...
                    labelFont{:}, 'Color', fdrColor);
            else
                text(ax, 0.99, 0.97, sprintf('FDR (q < %.2f): no significant time points (min q = %.3f)', ...
                    flowConfig.significanceAlpha, min(adjustedPValues, [], 'omitnan')), ...
                    'Units', 'normalized', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', ...
                    labelFont{:}, 'Color', fdrColor);
            end
        end
        if isfinite(tRFT)
            text(ax, 99, tRFT, sprintf('RFT t* = %.2f', tRFT), ...
                'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', ...
                labelFont{:}, 'Color', rftColor);
        end
        if isfinite(tBonf)
            text(ax, 99, tBonf, sprintf('Bonferroni t* = %.2f', tBonf), ...
                'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', ...
                labelFont{:}, 'Color', bonfColor);
        end
        yyaxis(ax, 'left');
    else
        text(ax, 2, 0, strrep(char(status), '_', ' '), ...
            'FontSize', 8, 'FontName', 'Times New Roman', 'FontWeight', 'bold', ...
            'VerticalAlignment', 'bottom');
    end
end

% ── Shared legend: one model + one sensor entry per participant ──────────────
% Ordered: all model handles first (row 1), all sensor handles second (row 2).
% Missing entries (no data) are silently skipped.
allHandles = {};
allLabels  = {};
for iP = 1:numel(participantIds)
    h = legendModelHandles{iP};
    if ~isempty(h) && isgraphics(h)
        allHandles{end+1} = h; %#ok<AGROW>
        allLabels{end+1}  = sprintf('%s Simulation', legendLabels{iP}); %#ok<AGROW>
    end
end
nModelEntries = numel(allHandles);
for iP = 1:numel(participantIds)
    h = legendSensorHandles{iP};
    if ~isempty(h) && isgraphics(h)
        allHandles{end+1} = h; %#ok<AGROW>
        allLabels{end+1}  = sprintf('%s Measured Squared Velocity', legendLabels{iP}); %#ok<AGROW>
    end
end

if ~isempty(allHandles)
    % Attach legend to the first tile so it lands at 'south' of the layout
    firstAx = nexttile(tl, 1);
    if doPresentation == 1
        lgd = legend(firstAx, [allHandles{:}], allLabels, ...
            'Location',    'southoutside', ...
            'Orientation', 'horizontal', ...
            'Box',         'off', ...
            'FontName',    'Arial', ...
            'FontWeight',  'bold');
    else
        lgd = legend(firstAx, [allHandles{:}], allLabels, ...
            'Location',    'southoutside', ...
            'Orientation', 'horizontal', ...
            'Box',         'off', ...
            'FontName',    'Times New Roman', ...
            'FontWeight',  'bold');
    end
    lgd.Layout.Tile  = 'south';
    lgd.AutoUpdate   = 'off';
    % Row 1 = model (solid), row 2 = sensor (dashed)
    lgd.NumColumns   = max(nModelEntries, 1);
end

if doPresentation == 1
    exportFigureVector(fig, fullfile(outputDir, [resName, '_Pres.pdf']));
else
    exportFigureVector(fig, fullfile(outputDir, [resName, '.pdf']));
end
end


% % ── Local helper (copy of the shared version to keep this file self-contained)
% function lighterColor = lightenColor(color, blendFactor)
% blendFactor  = max(0, min(1, blendFactor));
% lighterColor = color + (1 - color) * blendFactor;
% end
% 
% function drawSignalBand(ax, xValues, meanCurve, stdCurve, color)
% xValues = xValues(:).';
% yUpper  = (meanCurve(:) + stdCurve(:)).';
% yLower  = (meanCurve(:) - stdCurve(:)).';
% fill(ax, [xValues, fliplr(xValues)], [yUpper, fliplr(yLower)], color, ...
%     'FaceAlpha',        0.12, ...
%     'EdgeColor',        'none', ...
%     'HandleVisibility', 'off');
% end


% Computes the critical t-threshold for the SPM analysis.
function thresholdValue = calculateSPMTThreshold(nCurves, alpha)
if ~isfinite(nCurves) || nCurves < 2
    thresholdValue = NaN;
    return;
end

degreesOfFreedom = nCurves - 1;
targetP = alpha;
lowerBound = 0;
upperBound = 50;
for iIter = 1:80
    midPoint = 0.5 * (lowerBound + upperBound);
    currentP = twoTailedTPValue(midPoint, degreesOfFreedom);
    if currentP > targetP
        lowerBound = midPoint;
    else
        upperBound = midPoint;
    end
end
thresholdValue = 0.5 * (lowerBound + upperBound);
end


% Corrected two-tailed critical t-thresholds for the continuous comparison:
%   tRFT  - random field theory (spm1d paired t-test on the full curves),
%           NaN if spm1d is not available
%   tBonf - Bonferroni across all time points (alpha / number of nodes)
function [tRFT, tBonf] = calculateCorrectedTThresholds(modelMatrix, sensorMatrix, alpha, flowConfig)
nNodes = size(modelMatrix, 1);
df     = size(modelMatrix, 2) - 1;
xBonf  = betaincinv(alpha / nNodes, df / 2, 0.5);
tBonf  = sqrt(df * (1 - xBonf) / xBonf);

tRFT = NaN;
haveSpm1d = ~isempty(which('spm1d.stats.ttest_paired')) && exist('spm_uc', 'file') == 2;
if ~haveSpm1d && isfield(flowConfig, 'spm1dPath') && isfolder(flowConfig.spm1dPath)
    addpath(genpath(flowConfig.spm1dPath));
    haveSpm1d = ~isempty(which('spm1d.stats.ttest_paired')) && exist('spm_uc', 'file') == 2;
end
if ~haveSpm1d
    warning('plotSurfData:spm1dMissing', 'spm1d not found; RFT threshold not shown.');
    return;
end
if any(~isfinite(modelMatrix(:))) || any(~isfinite(sensorMatrix(:)))
    warning('plotSurfData:incompleteCurves', 'Incomplete curves; RFT threshold not computed.');
    return;
end
spmResult = spm1d.stats.ttest_paired(modelMatrix.', sensorMatrix.');
spmInf    = spmResult.inference(alpha, 'two_tailed', true);
tRFT      = spmInf.zstar;
end


% Shades the time regions where significantMask is true.
function shadeSignificantPhases(ax, xPercent, significantMask, yLimits)
if isempty(significantMask) || ~any(significantMask) || any(~isfinite(yLimits))
    return;
end

phaseRanges = maskToIndexRanges(significantMask);
for iPhase = 1:size(phaseRanges, 1)
    xStart = xPercent(phaseRanges(iPhase, 1));
    xEnd = xPercent(phaseRanges(iPhase, 2));
    patch(ax, [xStart, xEnd, xEnd, xStart], ...
        [yLimits(1), yLimits(1), yLimits(2), yLimits(2)], ...
        [1.0, 0.88, 0.88], 'EdgeColor', 'none', 'FaceAlpha', 0.40, 'HandleVisibility', 'off');
    xline(ax, xStart, ':', 'Color', [0.80, 0.35, 0.35], 'LineWidth', 1.0, 'HandleVisibility', 'off');
    xline(ax, xEnd, ':', 'Color', [0.80, 0.35, 0.35], 'LineWidth', 1.0, 'HandleVisibility', 'off');
end
end


% Builds peak-aligned model/sensor/difference curve matrices for SPM analysis.
function [modelMatrix, sensorMatrix, diffMatrix] = buildPeakAlignedSPMMatrices(pairTable, signalConfig, targetLength)
modelMatrix = nan(targetLength, height(pairTable));
sensorMatrix = nan(targetLength, height(pairTable));
diffMatrix = nan(targetLength, height(pairTable));

for iRow = 1:height(pairTable)
    modelCurve = pairTable.(signalConfig.modelField){iRow};
    sensorCurve = pairTable.(signalConfig.sensorField){iRow};
    if isempty(modelCurve) || isempty(sensorCurve)
        continue;
    end

    modelCurve = resampleCurveToLength(modelCurve, targetLength);
    sensorCurve = resampleCurveToLength(sensorCurve, targetLength);
    [modelCurve, sensorCurve] = alignCurvesByPeak(modelCurve, sensorCurve);
    modelMatrix(:, iRow) = modelCurve(:);
    sensorMatrix(:, iRow) = sensorCurve(:);
    diffMatrix(:, iRow) = modelCurve(:) - sensorCurve(:);
end

validMask = any(isfinite(diffMatrix), 1);
modelMatrix = modelMatrix(:, validMask);
sensorMatrix = sensorMatrix(:, validMask);
diffMatrix = diffMatrix(:, validMask);
end


% Shifts shiftedCurve so its peak aligns with referenceCurve's peak.
function [referenceCurve, shiftedCurve] = alignCurvesByPeak(referenceCurve, shiftedCurve)
referenceCurve = referenceCurve(:);
shiftedCurve = shiftedCurve(:);
if isempty(referenceCurve) || isempty(shiftedCurve)
    return;
end

[~, referencePeakIdx] = max(referenceCurve);
[~, shiftedPeakIdx] = max(shiftedCurve);
peakLag = referencePeakIdx - shiftedPeakIdx;
shiftedCurve = circshift(shiftedCurve, peakLag);
end


% Exports a figure to a vector file (e.g. PDF).
function exportFigureVector(fig, outputFile)
% Export figures with consistent vector settings for the analysis outputs.
warningState = warning('query', 'MATLAB:print:ContentTypeImageSuggested');
warning('off', 'MATLAB:print:ContentTypeImageSuggested');
warningCleanup = onCleanup(@() warning(warningState)); %#ok<NASGU>
exportgraphics(fig, outputFile, 'Resolution', 600, 'ContentType','image');
fprintf('Figure saved successfully as %s.\n', outputFile);
end

% 
function muscleFmaxMap = createMuscleFmaxMap()
% Define muscle-specific Fmax values in Newtons here.
muscleFmaxMap = struct( ...
    'med_gas_r', 3116/2, ...
    'med_gas_l', 3116/2, ...
    'vas_lat_r', 3742/2, ...
    'vas_lat_l', 3742/2, ...
    'rect_fem_r', 2338/2, ...
    'rect_fem_l', 2338/2, ...
    'psoas_r', 2226/2, ...
    'psoas_l', 2226/2, ...
    'soleus_r', 7098/2,...
    'soleus_l', 7098/2,...
    'vas_int_r', 2730/2,...
    'vas_int_l', 2730/2, ...
    'bifemsh_r', 1608/2, ...
    'bifemsh_l', 1608/2);
end


% function muscleFmaxMap = createMuscleFmaxMap()
% % Define muscle-specific Fmax values in Newtons here.
% muscleFmaxMap = struct( ...
%     'med_gas_r', 1, ...
%     'med_gas_l', 1, ...
%     'vas_lat_r', 1, ...
%     'vas_lat_l', 1, ...
%     'rect_fem_r', 1, ...
%     'rect_fem_l', 1, ...
%     'psoas_r', 1, ...
%     'psoas_l', 1, ...
%     'soleus_r', 1,...
%     'soleus_l', 1,...
%     'vas_int_r', 1,...
%     'vas_int_l', 1, ...
%     'bifemsh_r', 1, ...
%     'bifemsh_l', 1);
% end

clearvars;
close all;
clc;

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
poseOmission.contains = {
    'elbow',...
    'arm',...
    'pelvis'
    };

participantMetadata = table( ...
    ["participant_01"; "participant_02"; "participant_03"], ...
    ["frontside"; "backside"; "frontside"], ...
    ["regular"; "regular"; "goofy"], ...
    'VariableNames', {'participantId', 'turnDirection', 'stance'});

flowConfig = struct();
flowConfig.searchRoots = {path2repo, fullfile(path2repo, 'surfboardData')};
flowConfig.signalColumn = 8;
flowConfig.signalScale = 0.5;
flowConfig.maxLagFraction = 0.25;
flowConfig.normalizedSamples = 101;
flowConfig.significanceAlpha = 0.05;

primaryAngleNames = { ...
    'hip_flexion_r', 'hip_adduction_r', 'hip_rotation_r', ...
    'knee_angle_r', 'ankle_angle_r', ...
    'hip_flexion_l', 'hip_adduction_l', 'hip_rotation_l', ...
    'knee_angle_l', 'ankle_angle_l'};

participantGroups = getParticipantGroups(path2repo);
if isempty(participantGroups)
    error('plotData:NoResultFiles', 'No participant result files were found in %s.', path2repo);
end

firstResult = loadResultFile(participantGroups(1).files{1});
settings = createPlotSettings(firstResult);
templateTable = firstResult.problem.extractData(firstResult.X, settings);
plotTable = templateTable(:, {'type', 'name', 'unit'});

participantSeries = repmat(createEmptyParticipantSeries(height(plotTable)), numel(participantGroups), 1);
for iParticipant = 1:numel(participantGroups)
    participantSeries(iParticipant) = summarizeParticipantGroup(participantGroups(iParticipant), settings, plotTable);
end
[participantSeries, omittedPoseNames] = omitPoseSignals(plotTable, participantSeries, poseOmission);
if ~isempty(omittedPoseNames)
    fprintf('Omitting pose-estimation traces for: %s\n', strjoin(omittedPoseNames, ', '));
end

rowMaskTransAngle = strcmp(plotTable.type, 'translation') | strcmp(plotTable.type, 'angle');
comparisonPlotTable = plotTable(rowMaskTransAngle, :);
comparisonSeries = subsetParticipantSeries(participantSeries, rowMaskTransAngle);
rowMaskAngle = strcmp(plotTable.type, 'angle');
anglePlotTable = plotTable(rowMaskAngle, :);
angleSeries = subsetParticipantSeries(participantSeries, rowMaskAngle);
rowMaskMoment = strcmp(plotTable.type, 'moment');
momentPlotTable = plotTable(rowMaskMoment, :);
momentSeries = subsetParticipantSeries(participantSeries, rowMaskMoment);

subPlotData(comparisonPlotTable, ...
    comparisonSeries, ...
    'ResTransAngle');
subPlotData(comparisonPlotTable, ...
    comparisonSeries, ...
    'ResTransAngleAllTrials', ...
    true);

metricsTable = computePoseComparisonMetrics(comparisonPlotTable, comparisonSeries);
metricsTable = annotatePrimaryLowerLimbMetrics(metricsTable, primaryAngleNames);
summaryTable = summarizePoseComparisonMetrics(metricsTable);
primaryLowerLimbSummaryTable = summarizePoseComparisonMetrics(metricsTable(metricsTable.isPrimaryLowerLimb, :));

metricsFile = fullfile(scriptDir, 'PoseVsInertialMetrics.csv');
summaryFile = fullfile(scriptDir, 'PoseVsInertialMetricsSummary.csv');
primaryLowerLimbSummaryFile = fullfile(scriptDir, 'PoseVsInertialPrimaryLowerLimbSummary.csv');
writetable(metricsTable, metricsFile);
writetable(summaryTable, summaryFile);
writetable(primaryLowerLimbSummaryTable, primaryLowerLimbSummaryFile);

fprintf('\nPose estimation vs inertial summary:\n');
disp(summaryTable);
fprintf('Detailed metrics written to %s\n', metricsFile);
fprintf('Summary metrics written to %s\n', summaryFile);
fprintf('Primary lower-limb summary written to %s\n', primaryLowerLimbSummaryFile);

kineticPerFileTable = computeKineticComparisonPerFile(participantGroups, participantMetadata, flowConfig);
kineticSummaryTable = summarizeKineticComparison(kineticPerFileTable);
[kineticContinuousSummaryTable, kineticContinuousPhaseTable] = computeKineticContinuousComparison(participantGroups, participantMetadata, flowConfig);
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

sensorSummarySeries = computeSurfboardSensorSeries(participantGroups, flowConfig);
rowMaskForce = strcmp(plotTable.type, 'GRF');
forceSeries = subsetParticipantSeries(participantSeries, rowMaskForce);
forcePlotTable = plotTable(rowMaskForce, :);
[verticalForcePlotTable, verticalForceSeries] = createVerticalForceSummary(forcePlotTable, forceSeries);
subPlotDataWithFlowSensor(plotTable(rowMaskForce, :), ...
    forceSeries, ...
    sensorSummarySeries, ...
    'ResForcesWithFlow', ...
    sprintf('FFS column %d proxy', flowConfig.signalColumn));
subPlotDataWithFlowSensor(plotTable(rowMaskForce, :), ...
    forceSeries, ...
    sensorSummarySeries, ...
    'ResForcesWithFlowAllTrials', ...
    sprintf('FFS column %d proxy', flowConfig.signalColumn), ...
    true);
subPlotData(verticalForcePlotTable, verticalForceSeries, 'ResForcesY');
subPlotData(verticalForcePlotTable, verticalForceSeries, 'ResForcesYAllTrials', true);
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

% subPlotData(momentPlotTable, ...
%     momentSeries, ...
%     'ResMoments');
%
% rowMaskForce = strcmp(plotTable.type, 'GRF');
% subPlotData(plotTable(rowMaskForce, :), ...
%     subsetParticipantSeries(participantSeries, rowMaskForce), ...
%     'ResForces');
%
% rowMaskActivation = strcmp(plotTable.type, 'a');
% subPlotData(plotTable(rowMaskActivation, :), ...
%     subsetParticipantSeries(participantSeries, rowMaskActivation), ...
%     'ResAct');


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


function label = formatParticipantLabel(groupName, nFiles)
tokens = regexp(groupName, 'participant_(\d+)', 'tokens', 'once');
if isempty(tokens)
    label = strrep(groupName, '_', ' ');
else
    label = sprintf('Participant %s', tokens{1});
end

if nFiles > 1
    label = sprintf('%s (n=%d)', label, nFiles);
end
end


function resultObj = loadResultFile(resultFile)
data = load(resultFile);
if ~isfield(data, 'result')
    error('plotData:MissingResult', 'File %s does not contain a ''result'' variable.', resultFile);
end
resultObj = data.result;
end


function settings = createPlotSettings(resultObj)
dofNames = resultObj.problem.model.dofs.Properties.RowNames;
idxTrans = ismember(dofNames, {'pelvis_tx', 'pelvis_ty', 'pelvis_tz'});

settings = struct();
settings.translation = dofNames(idxTrans);
settings.angle = dofNames(~idxTrans);

settings.torque = dofNames(resultObj.problem.model.idxTorqueDof);
end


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


function participantSeries = summarizeParticipantGroup(group, settings, plotTable)
nRows = height(plotTable);
participantSeries = createEmptyParticipantSeries(nRows);
participantSeries.name = group.name;
participantSeries.label = group.label;
participantSeries.nFiles = numel(group.files);

templateKeys = composeVariableKeys(plotTable);
simCurves = cell(nRows, 1);
poseCurves = cell(nRows, 1);

for iFile = 1:numel(group.files)
    resultObj = loadResultFile(group.files{iFile});
    currentTable = resultObj.problem.extractData(resultObj.X, settings);
    currentKeys = composeVariableKeys(currentTable(:, {'type', 'name', 'unit'}));
    [isMatch, currentIdx] = ismember(templateKeys, currentKeys);

    for iRow = 1:nRows
        if ~isMatch(iRow)
            continue;
        end

        idx = currentIdx(iRow);
        simCurves{iRow} = appendCurve(simCurves{iRow}, currentTable.sim{idx});
        if ismember('mean', currentTable.Properties.VariableNames)
            poseCurves{iRow} = appendCurve(poseCurves{iRow}, currentTable.mean{idx});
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


function keys = composeVariableKeys(plotTable)
keys = strcat(plotTable.type, '|', plotTable.name, '|', plotTable.unit);
end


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


function [verticalForcePlotTable, verticalForceSeries] = createVerticalForceSummary(grfPlotTable, grfSeries)
rightMask = strcmp(grfPlotTable.name, 'GRF_y_r');
leftMask = strcmp(grfPlotTable.name, 'GRF_y_l');
if ~any(rightMask) || ~any(leftMask)
    error('plotData:MissingVerticalForceSignals', 'Could not locate GRF_y_r and GRF_y_l in the GRF plot table.');
end

rightIdx = find(rightMask, 1, 'first');
leftIdx = find(leftMask, 1, 'first');
forceUnit = grfPlotTable.unit{rightIdx};

verticalForcePlotTable = table( ...
    {'GRF'; 'GRF'; 'GRF'}, ...
    {'GRF_y_r'; 'GRF_y_l'; 'GRF_y_total'}, ...
    {forceUnit; forceUnit; forceUnit}, ...
    'VariableNames', {'type', 'name', 'unit'});

verticalForceSeries = repmat(createEmptyParticipantSeries(height(verticalForcePlotTable)), numel(grfSeries), 1);
for iParticipant = 1:numel(grfSeries)
    verticalForceSeries(iParticipant).name = grfSeries(iParticipant).name;
    verticalForceSeries(iParticipant).label = grfSeries(iParticipant).label;
    verticalForceSeries(iParticipant).nFiles = grfSeries(iParticipant).nFiles;

    verticalForceSeries(iParticipant).simMean{1} = grfSeries(iParticipant).simMean{rightIdx};
    verticalForceSeries(iParticipant).simStd{1} = grfSeries(iParticipant).simStd{rightIdx};
    verticalForceSeries(iParticipant).simTrials{1} = grfSeries(iParticipant).simTrials{rightIdx};

    verticalForceSeries(iParticipant).simMean{2} = grfSeries(iParticipant).simMean{leftIdx};
    verticalForceSeries(iParticipant).simStd{2} = grfSeries(iParticipant).simStd{leftIdx};
    verticalForceSeries(iParticipant).simTrials{2} = grfSeries(iParticipant).simTrials{leftIdx};

    sumTrials = sumTrialCurveSets(grfSeries(iParticipant).simTrials{rightIdx}, grfSeries(iParticipant).simTrials{leftIdx});
    [sumMean, sumStd] = summarizeCurveSet(sumTrials);
    if isempty(sumMean)
        sumMean = sumMeanCurves(grfSeries(iParticipant).simMean{rightIdx}, grfSeries(iParticipant).simMean{leftIdx});
    end

    verticalForceSeries(iParticipant).simMean{3} = sumMean;
    verticalForceSeries(iParticipant).simStd{3} = sumStd;
    verticalForceSeries(iParticipant).simTrials{3} = sumTrials;
end
end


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


function metricsTable = computePoseComparisonMetrics(plotTable, participantSeries)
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

for iParticipant = 1:numel(participantSeries)
    for iRow = 1:height(plotTable)
        simCurve = participantSeries(iParticipant).simMean{iRow};
        poseCurve = participantSeries(iParticipant).poseMean{iRow};
        if isempty(simCurve) || isempty(poseCurve)
            continue;
        end

        poseCurve = adjustPoseCurveForComparison(plotTable.name{iRow}, poseCurve);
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


function metricsTable = annotatePrimaryLowerLimbMetrics(metricsTable, primaryAngleNames)
if isempty(metricsTable)
    metricsTable.isPrimaryLowerLimb = false(height(metricsTable), 1);
    return;
end

primaryAngleNames = string(primaryAngleNames(:));
metricsTable.isPrimaryLowerLimb = metricsTable.type == "angle" & ismember(metricsTable.name, primaryAngleNames);
end


function summaryTable = summarizePoseComparisonMetrics(metricsTable)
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


function [simAligned, poseAligned] = alignCurvesForComparison(simCurve, poseCurve)
targetLength = max(numel(simCurve), numel(poseCurve));
simAligned = resampleCurveToLength(simCurve, targetLength);
poseAligned = resampleCurveToLength(poseCurve, targetLength);
end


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


function rRMSE = calculateRelativeRMSESafe(x, y)
denominator = 0.5 * ((max(x) - min(x)) + (max(y) - min(y)));
if denominator < eps
    rRMSE = NaN;
    return;
end

rRMSE = calculateRelativeRMSE(x, y);
end


function pearson = calculatePearsonSafe(x, y)
if isConstantSignal(x) || isConstantSignal(y)
    pearson = NaN;
    return;
end

pearson = calculateCORR(x, y);
end


function tf = isConstantSignal(x)
tf = max(x) - min(x) < eps;
end


function poseCurve = adjustPoseCurveForComparison(signalName, poseCurve)
poseCurve = poseCurve(:);
if contains(signalName, 'hip')
   % poseCurve = poseCurve - 60;
end
end


function kineticPerFileTable = computeKineticComparisonPerFile(participantGroups, participantMetadata, flowConfig)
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
        modeledSignals = extractModeledBoardForceSignals(resultObj);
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


function [continuousSummaryTable, continuousPhaseTable] = computeKineticContinuousComparison(participantGroups, participantMetadata, flowConfig)
validateParticipantMetadata(participantGroups, participantMetadata);

waveformPairs = collectNormalizedKineticWaveformPairs(participantGroups, participantMetadata, flowConfig);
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


function waveformPairs = collectNormalizedKineticWaveformPairs(participantGroups, participantMetadata, flowConfig)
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
        modeledSignals = extractModeledBoardForceSignals(resultObj);

        rowCount = rowCount + 1;
        participantId(rowCount) = string(participantGroups(iParticipant).name);
        participant(rowCount) = string(formatParticipantLabel(participantGroups(iParticipant).name, 1));
        turnDirection(rowCount) = string(metadataRow.turnDirection);
        stance(rowCount) = string(metadataRow.stance);
        resultFile(rowCount) = string(currentResultFile);
        surfboardFile(rowCount) = string(matchedSurfboardFile);
        resultantDiff{rowCount} = createStandardizedDifferenceCurve(modeledSignals.resultant, flowSignal, flowConfig.normalizedSamples);
        verticalDiff{rowCount} = createStandardizedDifferenceCurve(modeledSignals.vertical, flowSignal, flowConfig.normalizedSamples);
    end
end

waveformPairs = table( ...
    participantId(1:rowCount), ...
    participant(1:rowCount), ...
    turnDirection(1:rowCount), ...
    stance(1:rowCount), ...
    resultFile(1:rowCount), ...
    surfboardFile(1:rowCount), ...
    resultantDiff(1:rowCount), ...
    verticalDiff(1:rowCount), ...
    'VariableNames', {'participantId', 'participant', 'turnDirection', 'stance', 'resultFile', 'surfboardFile', 'resultantDiff', 'verticalDiff'});
end


function diffCurve = createStandardizedDifferenceCurve(modelSignal, flowSignal, targetLength)
modelCurve = resampleCurveToLength(modelSignal, targetLength);
flowCurve = resampleCurveToLength(flowSignal, targetLength);
diffCurve = standardizeSignal(modelCurve) - standardizeSignal(flowCurve);
end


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


function percent = indexToPercent(indexValue, nSamples)
if nSamples <= 1
    percent = 0;
    return;
end

percent = 100 * (indexValue - 1) / (nSamples - 1);
end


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

metric = strings(numel(metricNames), 1);
unit = strings(numel(metricNames), 1);
nFrontside = nan(numel(metricNames), 1);
nBackside = nan(numel(metricNames), 1);
frontsideMean = nan(numel(metricNames), 1);
backsideMean = nan(numel(metricNames), 1);
meanDifference = nan(numel(metricNames), 1);
testName = strings(numel(metricNames), 1);
pValue = nan(numel(metricNames), 1);
cohensD = nan(numel(metricNames), 1);
effectMagnitude = strings(numel(metricNames), 1);

for iMetric = 1:numel(metricNames)
    currentMetric = metricNames{iMetric};
    frontValues = biomechanicsParticipantTable.(currentMetric)(frontMask);
    backValues = biomechanicsParticipantTable.(currentMetric)(backMask);
    frontValues = frontValues(~isnan(frontValues));
    backValues = backValues(~isnan(backValues));

    metric(iMetric) = string(currentMetric);
    unit(iMetric) = string(inferMetricUnit(currentMetric));
    nFrontside(iMetric) = numel(frontValues);
    nBackside(iMetric) = numel(backValues);
    frontsideMean(iMetric) = mean(frontValues, 'omitnan');
    backsideMean(iMetric) = mean(backValues, 'omitnan');
    meanDifference(iMetric) = frontsideMean(iMetric) - backsideMean(iMetric);
    [testName(iMetric), pValue(iMetric)] = compareIndependentSamples(frontValues, backValues);
    cohensD(iMetric) = calculateCohensD(frontValues, backValues);
    effectMagnitude(iMetric) = interpretCohensD(cohensD(iMetric));
end

biomechanicsGroupTable = table( ...
    metric, ...
    unit, ...
    nFrontside, ...
    nBackside, ...
    frontsideMean, ...
    backsideMean, ...
    meanDifference, ...
    testName, ...
    pValue, ...
    cohensD, ...
    effectMagnitude, ...
    'VariableNames', {'metric', 'unit', 'nFrontside', 'nBackside', 'frontsideMean', 'backsideMean', ...
    'meanDifference', 'testName', 'pValue', 'cohensD', 'effectMagnitude'});
end


function sensorSummarySeries = computeSurfboardSensorSeries(participantGroups, flowConfig)
sensorSummarySeries = repmat(createEmptySensorSummary(), numel(participantGroups), 1);

for iParticipant = 1:numel(participantGroups)
    matchedSurfboardFiles = cell(numel(participantGroups(iParticipant).files), 1);
    for iFile = 1:numel(participantGroups(iParticipant).files)
        matchedSurfboardFiles{iFile} = lookupSurfboardFile(participantGroups(iParticipant).name, participantGroups(iParticipant).files{iFile}, flowConfig);
    end
    matchedSurfboardFiles = unique(matchedSurfboardFiles(~cellfun(@isempty, matchedSurfboardFiles)), 'stable');

    flowCurves = cell(numel(matchedSurfboardFiles), 1);
    velocityCurves = cell(numel(matchedSurfboardFiles), 1);
    for iFile = 1:numel(matchedSurfboardFiles)
        [flowCurves{iFile}, velocityCurves{iFile}] = loadSurfboardSignals(matchedSurfboardFiles{iFile}, flowConfig);
    end

    [flowMean, flowStd] = summarizeCurveSet(flowCurves);
    [velocityMean, velocityStd] = summarizeCurveSet(velocityCurves);

    sensorSummarySeries(iParticipant).name = participantGroups(iParticipant).name;
    sensorSummarySeries(iParticipant).label = formatParticipantLabel(participantGroups(iParticipant).name, 1);
    sensorSummarySeries(iParticipant).nFiles = numel(matchedSurfboardFiles);
    sensorSummarySeries(iParticipant).flowMean = flowMean;
    sensorSummarySeries(iParticipant).flowStd = flowStd;
    sensorSummarySeries(iParticipant).flowTrials = normalizeTrialSet(flowCurves);
    sensorSummarySeries(iParticipant).velocityMean = velocityMean;
    sensorSummarySeries(iParticipant).velocityStd = velocityStd;
    sensorSummarySeries(iParticipant).velocityTrials = normalizeTrialSet(velocityCurves);
end
end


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
participantColors = lines(max(numel(plotSeries), 1));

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
    color = participantColors(iSeries, :);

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
scriptDir = fileparts(mfilename('fullpath'));
exportgraphics(fig, fullfile(scriptDir, [resName, '.eps']), 'ContentType', 'vector', 'Resolution', 600);
fprintf('Figure saved successfully as %s.eps at 600 DPI.\n', resName);
end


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


function validateParticipantMetadata(participantGroups, participantMetadata)
groupIds = string({participantGroups.name}).';
metadataIds = string(participantMetadata.participantId);
missingIds = setdiff(groupIds, metadataIds);

if ~isempty(missingIds)
    error('plotData:MissingParticipantMetadata', 'Missing participant metadata for: %s', strjoin(cellstr(missingIds), ', '));
end
end


function metadataRow = getParticipantMetadataRow(participantMetadata, participantId)
metadataMask = string(participantMetadata.participantId) == string(participantId);
if ~any(metadataMask)
    error('plotData:UnknownParticipant', 'No metadata entry found for %s.', participantId);
end

metadataRow = participantMetadata(find(metadataMask, 1, 'first'), :);
end


function modeledSignals = extractModeledBoardForceSignals(resultObj)
settings = createPlotSettings(resultObj);
currentTable = resultObj.problem.extractData(resultObj.X, settings);
grfTable = currentTable(strcmp(currentTable.type, 'GRF'), {'name', 'unit', 'sim'});

grfXRight = getSignalFromTable(grfTable, 'GRF_x_r');
grfYRight = getSignalFromTable(grfTable, 'GRF_y_r');
grfZRight = getSignalFromTable(grfTable, 'GRF_z_r');
grfXLeft = getSignalFromTable(grfTable, 'GRF_x_l');
grfYLeft = getSignalFromTable(grfTable, 'GRF_y_l');
grfZLeft = getSignalFromTable(grfTable, 'GRF_z_l');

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
modeledSignals.unit = string(grfTable.unit{1});
end


function signal = getSignalFromTable(dataTable, signalName)
signal = [];
signalMask = strcmp(dataTable.name, signalName);
if ~any(signalMask)
    return;
end

signal = dataTable.sim{find(signalMask, 1, 'first')};
signal = signal(:);
end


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


function identifier = extractNumericIdentifier(textValue, pattern)
identifier = "";
tokens = regexp(char(textValue), pattern, 'tokens', 'once');
if isempty(tokens)
    return;
end

identifier = string(str2double(tokens{1}));
end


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
end

if isfield(surfboardStruct, 'velocity') && ~isempty(surfboardStruct.velocity)
    velocitySignal = double(surfboardStruct.velocity(:));
    velocitySignal = cleanSignal(velocitySignal);
end
end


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


function pearson = calculateWaveformPearson(x, y)
[xAligned, yAligned] = alignCurvesForComparison(x, y);
pearson = calculatePearsonSafe(xAligned, yAligned);
end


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


function baseAngleNames = getPrimaryAngleBaseNames(primaryAngleNames)
angleNames = string(primaryAngleNames(:));
baseAngleNames = regexprep(angleNames, '_(r|l)$', '');
baseAngleNames = unique(cellstr(baseAngleNames), 'stable');
end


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


function peakValue = calculatePeakAbsSafe(curve)
if isempty(curve)
    peakValue = NaN;
    return;
end

peakValue = max(abs(curve), [], 'omitnan');
end


function rangeValue = calculateRangeSafe(curve)
if isempty(curve)
    rangeValue = NaN;
    return;
end

rangeValue = max(curve, [], 'omitnan') - min(curve, [], 'omitnan');
end


function [testName, pValue] = compareIndependentSamples(frontValues, backValues)
frontValues = frontValues(:);
frontValues = frontValues(isfinite(frontValues));
backValues = backValues(:);
backValues = backValues(isfinite(backValues));

if numel(frontValues) < 2 || numel(backValues) < 2
    testName = "insufficient_sample_size";
    pValue = NaN;
    return;
end

if shouldUseParametricTest(frontValues, backValues)
    pValue = calculateWelchTTestPValue(frontValues, backValues);
    testName = "welch_ttest";
    return;
end

pValue = calculateMannWhitneyPValue(frontValues, backValues);
testName = "mann_whitney_u";
end


function tf = shouldUseParametricTest(frontValues, backValues)
tf = false;
if numel(frontValues) < 3 || numel(backValues) < 3
    return;
end

frontP = calculateJarqueBeraPValue(frontValues);
backP = calculateJarqueBeraPValue(backValues);
tf = frontP >= 0.05 && backP >= 0.05;
end


function cohensD = calculateCohensD(frontValues, backValues)
if numel(frontValues) < 2 || numel(backValues) < 2
    cohensD = NaN;
    return;
end

pooledStd = sqrt(((numel(frontValues) - 1) * var(frontValues, 0) + (numel(backValues) - 1) * var(backValues, 0)) / ...
    (numel(frontValues) + numel(backValues) - 2));
if pooledStd < eps
    cohensD = NaN;
    return;
end

cohensD = (mean(frontValues) - mean(backValues)) / pooledStd;
end


function magnitude = interpretCohensD(cohensD)
if ~isfinite(cohensD)
    magnitude = "not_available";
    return;
end

absD = abs(cohensD);
if absD >= 0.8
    magnitude = "large";
elseif absD >= 0.5
    magnitude = "medium";
elseif absD >= 0.2
    magnitude = "small";
else
    magnitude = "trivial";
end
end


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


function tieCounts = countTies(values)
[uniqueValues, ~, tieIdx] = unique(values(:));
tieCounts = accumarray(tieIdx, 1, [numel(uniqueValues), 1]);
tieCounts = tieCounts(tieCounts > 1);
end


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


function pValue = twoTailedNormalPValue(zScore)
if ~isfinite(zScore)
    pValue = NaN;
    return;
end

pValue = erfc(abs(zScore) / sqrt(2));
pValue = min(max(pValue, 0), 1);
end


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


function drawSignalBand(ax, xValues, meanCurve, stdCurve, color)
xValues = xValues(:).';
yUpper = (meanCurve(:) + stdCurve(:)).';
yLower = (meanCurve(:) - stdCurve(:)).';
fill(ax, [xValues, fliplr(xValues)], [yUpper, fliplr(yLower)], color, ...
    'FaceAlpha', 0.12, ...
    'EdgeColor', 'none', ...
    'HandleVisibility', 'off');
end


function lighterColor = lightenColor(color, blendFactor)
blendFactor = max(0, min(1, blendFactor));
lighterColor = color + (1 - color) * blendFactor;
end

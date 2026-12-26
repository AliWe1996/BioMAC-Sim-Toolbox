%======================================================================
%> @file +WavePool/Analysis/subPlotData.m
%> @brief Tiled-layout plot of simulation curves (angles/moments/forces)
%>        overlaid with pose-estimation/flow-sensor traces on a secondary
%>        y-axis, per participant, exported as a figure file
%>
%> @author Alexander Weiss
%> @date Apr, 2026
%======================================================================
function subPlotData(plotTable, participantSeries, resName, showAllTrials, doPresentation)
% Plot simulation curves together with auxiliary pose/flow traces.
%   For each valid signal, the simulation mean (+/-std) is drawn on a left
%   y-axis; pose/flow-sensor data is deferred and drawn on a secondary right
%   y-axis after the tiled layout is finalised (right-axis position depends
%   on the final tile geometry, which is only known after drawnow).
if nargin < 4
    showAllTrials = false;
end

if nargin < 5 
    doPresentation = 0;
end

numParticipants = numel(participantSeries);
participantColors = zeros(max(numParticipants, 1), 3);
for iParticipant = 1:numParticipants
    participantColors(iParticipant, :) = getWavePoolParticipantStyle(participantSeries(iParticipant).label).color;
end

figWidth  = 17.0;
figHeight = 22.0;

numCols  = 3;
if doPresentation == 1
    numCols = 2;
    figHeight = 9;
    figWidth = 21;
end


isForceYPlot = startsWith(resName, 'ResForcesY');   % incl. _FrontRear / AllTrials variants
if isForceYPlot
    figHeight = 8.5;
end
fig = figure('Color', 'w', 'Units', 'centimeters');
fig.Position = [2, 2, figWidth, figHeight];

% Restrict to signals allowed by shouldPlotSignal (excludes e.g. pro/mtp/elbow in default mode)
validIdx = find(cellfun(@shouldPlotSignal, plotTable.name, num2cell(doPresentation*ones(size(plotTable.name,1),1))));
numValid = numel(validIdx);
numRows  = ceil(numValid / numCols);
tl = tiledlayout(numRows, numCols, 'TileSpacing', 'tight', 'Padding', 'compact');

fs_title = 9;
fs_label = 8;
fs_axes  = 7;

legendSourceAx = [];

% For angle/translation plots: per-participant sim+pose handles, built during loop
legendHandles = gobjects(2 * max(numParticipants, 1), 1);
legendLabels  = cell(2 * max(numParticipants, 1), 1);
legendCount   = 0;
simLegendAdded  = false(numParticipants, 1);
poseLegendAdded = false(numParticipants, 1);

% Storage for deferred right-axis creation
leftAxes  = cell(numValid, 1);
rightAxes = cell(numValid, 1);

% Pre-find lumbar_extension row index once
lumbarIdx = find(strcmp(plotTable.name, 'lumbar_extension'), 1);

% ── For force plots: collect all handles so we can build a custom legend ──
% simHandles{iP} and poseHandles{iP} hold the actual line handle (or [])
forceSimHandles  = cell(numParticipants, 1);
forcePoseHandles = cell(numParticipants, 1);

for plotIdx = 1:numValid
    rowIdx = validIdx(plotIdx);
    ax = nexttile(tl);
    hold(ax, 'on');

    if isempty(legendSourceAx)
        legendSourceAx = ax;
    end
    leftAxes{plotIdx} = ax;

    sigName = regexprep(plotTable.name{rowIdx}, '_front$', ' (front leg)');
    sigName = regexprep(sigName, '_rear$', ' (rear leg)');
    sigName = strrep(sigName, '_', ' ');
    sigUnit = plotTable.unit{rowIdx};
    sigType = plotTable.type{rowIdx};

    hasPose = false;
    for iP = 1:numParticipants
        if ~isempty(participantSeries(iP).poseMean{rowIdx})
            hasPose = true; break;
        end
    end

    for iParticipant = 1:numParticipants
        color = participantColors(iParticipant, :);

        % ── Simulation (left axis) ──────────────────────────────────────
        ySim    = participantSeries(iParticipant).simMean{rowIdx};
        ySimStd = participantSeries(iParticipant).simStd{rowIdx};
        if ~isempty(ySim)
            simData = getappdata(ax, 'simData');
            if isempty(simData), simData = {}; end
            simData{end+1} = ySim;
            setappdata(ax, 'simData', simData);

            if showAllTrials
                simTrials  = participantSeries(iParticipant).simTrials{rowIdx};
                trialColor = lightenColor(color, 0.55);
                for iTrial = 1:numel(simTrials)
                    ct = simTrials{iTrial};
                    if isempty(ct), continue; end
                    xTrial = linspace(0, 100, numel(ct));
                    plot(ax, xTrial, ct, 'Color', trialColor, 'LineWidth', 0.8, ...
                        'LineStyle', '-', 'HandleVisibility', 'off');
                end
            end

            xSim = linspace(0, 100, numel(ySim));
            if ~showAllTrials && participantSeries(iParticipant).nFiles > 1 && ~isempty(ySimStd)
                drawStdBand(ax, xSim, ySim, ySimStd, color);   % HandleVisibility off inside
            end

            hSim = plot(ax, xSim, ySim, 'Color', color, 'LineWidth', 1.5, 'LineStyle', '-');

            if isForceYPlot
                % Store handle for custom legend (first tile only, to avoid duplicates)
                if plotIdx == 1
                    forceSimHandles{iParticipant} = hSim;
                end
            else
                if ~simLegendAdded(iParticipant)
                    legendCount = legendCount + 1;
                    legendHandles(legendCount) = plot(legendSourceAx, nan, nan, ...
                        'Color', color, 'LineWidth', 1.5, 'LineStyle', '-');
                    legendLabels{legendCount} = sprintf('%s Simulation', participantSeries(iParticipant).label);
                    simLegendAdded(iParticipant) = true;
                end
            end
        end

        % ── Flow / pose: defer actual plotting to after-layout pass ────
        yPose = participantSeries(iParticipant).poseMean{rowIdx};
        isTransAngle = startsWith(resName, 'ResTransAngle');   % incl. _FrontRear / AllTrials variants
        if ~isempty(yPose) && hasPose
            if isTransAngle
                yLumbar = [];
                if ~isempty(lumbarIdx) && contains(plotTable.name{rowIdx}, 'hip_flexion')
                    yLumbar = participantSeries(iParticipant).simMean{lumbarIdx};
                end
                yPose = adjustPoseCurve(plotTable.name{rowIdx}, yPose, yLumbar);
            end

            skipExtraShift = isForceYPlot;
            if ~isempty(ySim) && ~skipExtraShift
                yPose = circshiftMaxCorr(yPose, ySim);
            end

            xPose = linspace(0, 100, numel(yPose));

            poseData = getappdata(ax, 'poseData');
            if isempty(poseData), poseData = {}; end
            entry.xPose    = xPose;
            entry.yPose    = yPose;
            entry.yPoseStd = participantSeries(iParticipant).poseStd{rowIdx};
            entry.color    = color;
            entry.nFiles   = participantSeries(iParticipant).nFiles;
            entry.iParticipant = iParticipant;   % carry index for force legend
            if showAllTrials
                entry.poseTrials = participantSeries(iParticipant).poseTrials{rowIdx};
            else
                entry.poseTrials = {};
            end
            poseData{end+1} = entry;
            setappdata(ax, 'poseData', poseData);

            if ~isForceYPlot && ~poseLegendAdded(iParticipant)
                legendCount = legendCount + 1;
                legendHandles(legendCount) = plot(legendSourceAx, nan, nan, ...
                    'Color', color, 'LineWidth', 1.1, 'LineStyle', '--');
                legendLabels{legendCount} = sprintf('%s HPE/GNSS', participantSeries(iParticipant).label);
                poseLegendAdded(iParticipant) = true;
            end
            if isForceYPlot %&& ~poseLegendAdded(iParticipant)
                legendCount = legendCount + 1;
                legendHandles(legendCount) = plot(legendSourceAx, nan, nan, ...
                    'Color', color, 'LineWidth', 1.1, 'LineStyle', '--');
                legendLabels{legendCount} = sprintf('%s FFS', participantSeries(iParticipant).label);
                poseLegendAdded(iParticipant) = true;
            end
        end
    end

    % Style left axis
    title(ax, sigName, 'FontSize', fs_title, 'FontWeight', 'bold');
    ylabel(ax, [sigType, ' in ', sigUnit], 'FontSize', fs_label);
    if doPresentation == 1
        set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', fs_axes, 'LineWidth', 0.5, ...
        'FontName', 'Arial', 'FontWeight', 'bold');
    else
        set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', fs_axes, 'LineWidth', 0.5, ...
            'FontName', 'Times', 'FontWeight', 'bold');
    end

    grid(ax, 'on');
    ax.GridAlpha = 0.3;

    if plotIdx > (numValid - numCols)
        xlabel(ax, 'Bottom turn duration (%)', 'FontSize', fs_label);
    end
end

% ── Legend for angle/translation plots ──────────────────────────────────────
% (Force legend is built after the right-axis pass below; combines all sim/pose
%  line handles collected during the main loop above.)
if ~isForceYPlot && legendCount > 0
    legendHandles = legendHandles(1:legendCount);
    legendLabels  = legendLabels(1:legendCount);

    if numel(legendHandles) > 5
        oddIdx  = 1:2:legendCount;
        evenIdx = 2:2:legendCount;
        reorder = [oddIdx, evenIdx];
        legendHandles = legendHandles(reorder);
        legendLabels  = legendLabels(reorder);
    end

    lgd = legend(legendSourceAx, legendHandles, legendLabels, ...
        'Orientation', 'horizontal', 'FontSize', fs_axes, 'Box', 'off');
    lgd.Layout.Tile = 'north';
    lgd.NumColumns = ifelse(numel(legendHandles) > 5, ceil(legendCount/2), ...
        min(max(1, numParticipants), numel(legendLabels)));
end

% ── Deferred: create right axes after tiled layout positions are final ───────
% (axes Position must match the left axis exactly, which is only settled
%  once MATLAB has laid out the tiledlayout, hence the drawnow above)
drawnow;

isTransAngle = startsWith(resName, 'ResTransAngle');   % incl. _FrontRear / AllTrials variants

for plotIdx = 1:numValid
    ax       = leftAxes{plotIdx};
    poseData = getappdata(ax, 'poseData');
    if isempty(poseData), continue; end

    rowIdx = validIdx(plotIdx);

    if ~isTransAngle
        if doPresentation == 1
            axRight = axes('Position', ax.Position, ...
                'YAxisLocation', 'right', ...
                'Color',         'none', ...
                'Box',           'off', ...
                'XTick',         [], ...
                'FontSize',      fs_axes, ...
                'LineWidth',     1, ...
                'FontName',      'Arial', ...
                'FontWeight',    'bold');
        else
            axRight = axes('Position', ax.Position, ...
                'YAxisLocation', 'right', ...
                'Color',         'none', ...
                'Box',           'off', ...
                'XTick',         [], ...
                'FontSize',      fs_axes, ...
                'LineWidth',     1, ...
                'FontName',      'Times', ...
                'FontWeight',    'bold');
        end
        hold(axRight, 'on');
        linkaxes([ax, axRight], 'x');
        rightAxes{plotIdx} = axRight;
    end

    for k = 1:numel(poseData)
        e = poseData{k};
        trialColor = lightenColor(e.color, 0.55);

        for iTrial = 1:numel(e.poseTrials)
            ct = e.poseTrials{iTrial};
            if isempty(ct), continue; end
            xTrial = linspace(0, 100, numel(ct));
            if ~isTransAngle
                ct = adjustPoseCurve('', ct);
                plot(axRight, xTrial, ct, 'Color', trialColor, 'LineWidth', 0.8, ...
                    'LineStyle', '--', 'HandleVisibility', 'off');
            else
                plot(ax, xTrial, ct, 'Color', trialColor, 'LineWidth', 0.8, ...
                    'LineStyle', '--', 'HandleVisibility', 'off');
            end
        end

        if ~isempty(e.yPoseStd) && e.nFiles > 1
            if ~isTransAngle
                drawStdBand(axRight, e.xPose, e.yPose, e.yPoseStd, e.color);
            else
                drawStdBand(ax, e.xPose, e.yPose, e.yPoseStd, e.color);
            end
        end

        yPosePlot = e.yPose;
        if ~isTransAngle
            hPose = plot(axRight, e.xPose, yPosePlot, 'Color', e.color, ...
                'LineWidth', 1.1, 'LineStyle', '--');
            % Collect handle for force legend (first tile only)
            if isForceYPlot %&& plotIdx == 1
                forcePoseHandles{e.iParticipant} = hPose;
            end
        else
            plot(ax, e.xPose, yPosePlot, 'Color', e.color, ...
                'LineWidth', 1.1, 'LineStyle', '--', 'HandleVisibility', 'off');
        end
    end

    simData = getappdata(ax, 'simData');
    if ~isTransAngle
        alignSecondaryAxis(ax, axRight, simData, poseData);

        % ── Scaling factor annotation ────────────────────────────────
        leftSpan  = diff(ax.YLim);
        rightSpan = diff(axRight.YLim);
        if isfinite(leftSpan) && isfinite(rightSpan) && rightSpan > eps
            scaleFactor = leftSpan / rightSpan;
            if isForceYPlot
                unitStr = 'BW/v^2';
            else
                unitStr = sprintf('%s/%s', plotTable.unit{rowIdx}, plotTable.unit{rowIdx});
            end

            if doPresentation == 1
                text(ax, 98, ax.YLim(2), ...
                    sprintf('\\times%.2f %s', scaleFactor, unitStr), ...
                    'HorizontalAlignment', 'right', ...
                    'VerticalAlignment',   'top', ...
                    'FontSize',            10, ...
                    'FontName',            'Arial', ...
                    'FontWeight',          'bold', ...
                    'Color',               [0.4 0.4 0.4]);
            else
                text(ax, 98, ax.YLim(2), ...
                sprintf('\\times%.2f %s', scaleFactor, unitStr), ...
                'HorizontalAlignment', 'right', ...
                'VerticalAlignment',   'top', ...
                'FontSize',            6, ...
                'FontName',            'Times', ...
                'FontWeight',          'bold', ...
                'Color',               [0.4 0.4 0.4]);
            end
        end

        if isForceYPlot
            rightAxisLabel = 'Measured Squared Velocity (m^2/s^2)';
        else
            rightAxisLabel = sprintf('Pose estimate (%s)', plotTable.unit{rowIdx});
        end
        ylabel(axRight, rightAxisLabel, 'FontSize', fs_label);

        if doPresentation == 1
            set(axRight, 'TickDir', 'out', 'FontSize', fs_axes, 'LineWidth', 0.5, ...
                'FontName', 'Arial', 'FontWeight', 'bold', 'YColor', [0.4 0.4 0.4]);
        else
            set(axRight, 'TickDir', 'out', 'FontSize', fs_axes, 'LineWidth', 0.5, ...
                'FontName', 'Times', 'FontWeight', 'bold', 'YColor', [0.4 0.4 0.4]);
        end
    end
end

% ── Custom legend for force plots: 2 rows, colours grouped ──────────────────
% Row 1: solid sim lines  [P1_sim]  [P2_sim]  [P3_sim]
% Row 2: dashed flow lines [P1_flow] [P2_flow] [P3_flow]
% Missing participants are simply skipped.
if isForceYPlot
    % Build ordered handle / label lists, skipping empties
    allHandles = {};
    allLabels  = {};
    for iP = 1:numParticipants
        h = forceSimHandles{iP};
        if ~isempty(h) && isgraphics(h)
            allHandles{end+1} = h; %#ok<AGROW>
            allLabels{end+1}  = sprintf('%s Simulation', participantSeries(iP).label); %#ok<AGROW>
        end
    end
    nSim = numel(allHandles);
    for iP = 1:numParticipants
        h = forcePoseHandles{iP};
        if ~isempty(h) && isgraphics(h)
            allHandles{end+1} = h; %#ok<AGROW> 
            allLabels{end+1}  = sprintf('%s Measured Squared Velocity', participantSeries(iP).label); %#ok<AGROW>
        else
            allHandles{end+1} = plot(NaN,NaN, 'HandleVisibility','off');
            allHandles{end}.Color = [0, 0, 0];
            allHandles{end}.LineWidth = 0.01;
            allHandles{end}.LineStyle = 'none';
            allLabels{end+1} = '';
        end
        %        if iP ~= 2
        % 
        % else
        %     allLabels{end+1}  = '';
        % end
    end

    if ~isempty(allHandles)
        lgd = legend(legendSourceAx, [allHandles{:}], allLabels, ...
            'Orientation', 'horizontal', ...
            'FontSize',    fs_axes, ...
            'Box',         'off');
        lgd.Layout.Tile = 'north';
        % NumColumns = number of sim entries → puts all sim in row 1, flow in row 2
        lgd.NumColumns = max(nSim, 1);
    end
end

drawnow; % let legend update layout first

for plotIdx = 1:numValid
    if ~isTransAngle %&& ~isempty(rightAxes{plotIdx})
        ax      = leftAxes{plotIdx};
        axRight = rightAxes{plotIdx};
        axRight.Position = ax.Position;
    end
end

warningState   = warning('query', 'MATLAB:print:ContentTypeImageSuggested');
warning('off', 'MATLAB:print:ContentTypeImageSuggested');
warningCleanup = onCleanup(@() warning(warningState));
if doPresentation == 1
    exportgraphics(fig, [resName, '_Pres.eps'], 'Resolution', 600);
else
    exportgraphics(fig, [resName, '.pdf'], 'Resolution', 600, 'ContentType','image');
end
fprintf('Figure saved successfully as %s.eps at 600 DPI.\n', resName);

end


% ── Helpers ──────────────────────────────────────────────────────────────────

% Circularly shifts source to the lag that maximizes cross-correlation with reference.
function out = circshiftMaxCorr(source, reference)
ref = reference(:) - mean(reference, 'omitnan');
sig = source(:)    - mean(source,    'omitnan');
[xc, lags] = xcorr(ref, sig);
[~, idx]   = max(xc);
out = circshift(source(:), lags(idx));
end

% Inline ternary helper: returns a if cond is true, otherwise b.
function out = ifelse(cond, a, b)
if cond, out = a; else, out = b; end
end

% True if signalName should be included in the tiled plot (excludes proximal/mtp/elbow/arm, plus more in presentation mode).
function tf = shouldPlotSignal(signalName, doPresentation)
signalName = lower(signalName);
if doPresentation == 1
    tf = ~contains(signalName, 'pro')   && ...
        ~contains(signalName, 'mtp')   && ...
        ~contains(signalName, 'elbow') && ...
        ~contains(signalName, 'arm') && ...
        ~contains(signalName, 'pelvis') && ...
        ~contains(signalName, 'adduction') && ...
        ~contains(signalName, 'rotation') && ...
        ~contains(signalName, 'subtalar') && ...
        ~contains(signalName, 'lumbar') && ...
        ~contains(signalName, 'ankle') && ...
        ~contains(signalName, 'hip');
else
    tf = ~contains(signalName, 'pro')   && ...
        ~contains(signalName, 'mtp')   && ...
        ~contains(signalName, 'elbow') && ...
        ~contains(signalName, 'arm');
end
end

function drawStdBand(ax, xValues, meanCurve, stdCurve, color)
% HandleVisibility is always 'off' so fill patches never appear in the legend.
xValues = xValues(:).';
yUpper  = (meanCurve(:) + stdCurve(:)).';
yLower  = (meanCurve(:) - stdCurve(:)).';
fill(ax, [xValues, fliplr(xValues)], [yUpper, fliplr(yLower)], color, ...
    'FaceAlpha',        0.12, ...
    'EdgeColor',        'none', ...
    'HandleVisibility', 'off');
end

% Blends an RGB color toward white by blendFactor (0 = unchanged, 1 = white).
function lighterColor = lightenColor(color, blendFactor)
blendFactor  = max(0, min(1, blendFactor));
lighterColor = color + (1 - color) * blendFactor;
end

% Scales/offsets the right y-axis so its data visually overlaps the left axis data (matched on robust span/center).
function alignSecondaryAxis(axLeft, axRight, leftCurves, rightCurves)
leftValues  = flattenCurveSet(leftCurves);
rightValues = flattenPoseEntries(rightCurves);
if isempty(leftValues) || isempty(rightValues), return; end

leftSpan  = robustSpan(leftValues);
rightSpan = robustSpan(rightValues);
if ~(isfinite(leftSpan) && isfinite(rightSpan)) || leftSpan <= eps || rightSpan <= eps
    return;
end

gain        = leftSpan / rightSpan;
leftCenter  = mean(leftValues,  'omitnan');
rightCenter = mean(rightValues, 'omitnan');
offset      = leftCenter - gain * rightCenter;

leftLimits  = axLeft.YLim;
rightLimits = (leftLimits - offset) / gain;
if ~all(isfinite(rightLimits)) || diff(rightLimits) <= eps, return; end
axRight.YLim = rightLimits;
end

% Concatenates all finite values across a cell array of curves into one vector.
function values = flattenCurveSet(curveSet)
values = [];
if isempty(curveSet), return; end
for iCurve = 1:numel(curveSet)
    c = curveSet{iCurve};
    if ~isempty(c), values = [values; c(:)]; end %#ok<AGROW>
end
values = values(isfinite(values));
end

% Concatenates all finite pose mean/trial values across the deferred poseData entries into one vector.
function values = flattenPoseEntries(poseEntries)
values = [];
if isempty(poseEntries), return; end
for iEntry = 1:numel(poseEntries)
    e = poseEntries{iEntry};
    values = [values; e.yPose(:)]; %#ok<AGROW>
    for iTrial = 1:numel(e.poseTrials)
        ct = e.poseTrials{iTrial};
        if ~isempty(ct), values = [values; ct(:)]; end %#ok<AGROW>
    end
end
values = values(isfinite(values));
end

% Outlier-robust data span (95th minus 5th percentile), falling back to full range if degenerate.
function span = robustSpan(values)
if isempty(values), span = NaN; return; end
upperBound = prctile(values, 95);
lowerBound = prctile(values, 5);
span = upperBound - lowerBound;
if ~(isfinite(span) && span > eps)
    span = max(values) - min(values);
end
end

% Applies a lumbar-rotation correction to a hip flexion pose curve.
function yPose = adjustPoseCurve(sigName, yPose, yLumbar)
yPose = yPose(:);
if nargin < 3 || isempty(yLumbar), return; end
if contains(sigName, 'hip_flexion')
    yLumbar = yLumbar(:);
    if numel(yLumbar) ~= numel(yPose)
        yLumbar = interp1(linspace(0,1,numel(yLumbar)), yLumbar, ...
                          linspace(0,1,numel(yPose)), 'linear', 'extrap');
        yLumbar = yLumbar(:);
    end
    yPose = yPose + yLumbar/2;
end
end


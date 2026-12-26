%======================================================================
%> @file +WavePool/Analysis/subPlotDataWithFlowSensor.m
%> @brief Tiled dual-axis plot of ground-reaction-force (left axis) versus
%>        surfboard flow-sensor signal (right axis) per participant
%>
%> @author Alexander Weiss
%> @date Apr, 2026
%======================================================================
function subPlotDataWithFlowSensor(plotTable, participantSeries, sensorSummarySeries, resName, flowLabel, showAllTrials)
% Plot GRF (left y-axis) against a surfboard flow-sensor signal (right y-axis).
%   One tile per signal in plotTable; each tile overlays every participant's
%   mean GRF curve with the corresponding flow-sensor mean curve.
if nargin < 6
    showAllTrials = false;
end

if isempty(plotTable)
    fprintf('No GRF signals available for %s.\n', resName);
    return;
end

if numel(participantSeries) ~= numel(sensorSummarySeries)
    error('subPlotDataWithFlowSensor:SeriesSizeMismatch', ...
        'Participant and sensor series must have the same number of entries.');
end

numParticipants = numel(participantSeries);
participantColors = lines(max(numParticipants, 1));

figWidth = 17.0;
figHeight = 12.0;
fig = figure('Color', 'w', 'Units', 'centimeters');
fig.Position = [2, 2, figWidth, figHeight];

numCols = 3;
numRows = ceil(height(plotTable) / numCols);
tiledlayout(numRows, numCols, 'TileSpacing', 'tight', 'Padding', 'compact');

fsTitle = 9;
fsLabel = 8;
fsAxes = 7;

legendSourceAx = [];
legendHandles = gobjects(2 * max(numParticipants, 1), 1);
legendLabels = cell(2 * max(numParticipants, 1), 1);
legendCount = 0;
grfLegendAdded = false(numParticipants, 1);
flowLegendAdded = false(numParticipants, 1);

for plotIdx = 1:height(plotTable)
    ax = nexttile;
    if isempty(legendSourceAx)
        legendSourceAx = ax;
    end

    yyaxis(ax, 'left');
    hold(ax, 'on');

    sigName = strrep(plotTable.name{plotIdx}, '_', ' ');
    sigUnit = plotTable.unit{plotIdx};

    % ---- Left axis: simulated GRF curves ----
    for iParticipant = 1:numParticipants
        color = participantColors(iParticipant, :);
        ySim = participantSeries(iParticipant).simMean{plotIdx};
        ySimStd = participantSeries(iParticipant).simStd{plotIdx};
        if isempty(ySim)
            continue;
        end

        xSim = linspace(0, 100, numel(ySim));
        if showAllTrials
            simTrials = participantSeries(iParticipant).simTrials{plotIdx};
            trialColor = lightenColor(color, 0.55);
            for iTrial = 1:numel(simTrials)
                currentTrial = simTrials{iTrial};
                if isempty(currentTrial)
                    continue;
                end
                xTrial = linspace(0, 100, numel(currentTrial));
                plot(ax, xTrial, currentTrial, 'Color', trialColor, 'LineWidth', 0.8, 'LineStyle', '-', 'HandleVisibility', 'off');
            end
        elseif participantSeries(iParticipant).nFiles > 1 && ~isempty(ySimStd)
            drawBand(ax, xSim, ySim, ySimStd, color);
        end

        plot(ax, xSim, ySim, 'Color', color, 'LineWidth', 1, 'LineStyle', '-');
        if ~grfLegendAdded(iParticipant)
            yyaxis(legendSourceAx, 'left');
            legendCount = legendCount + 1;
            legendHandles(legendCount) = plot(legendSourceAx, nan, nan, ...
                'Color', color, 'LineWidth', 1, 'LineStyle', '-');
            legendLabels{legendCount} = sprintf('%s GRF', participantSeries(iParticipant).label);
            grfLegendAdded(iParticipant) = true;
        end
    end

    % ---- Right axis: measured flow-sensor curves ----
    yyaxis(ax, 'right');
    hold(ax, 'on');
    for iParticipant = 1:numParticipants
        color = participantColors(iParticipant, :);
        yFlow = sensorSummarySeries(iParticipant).flowMean;
        yFlowStd = sensorSummarySeries(iParticipant).flowStd;
        if isempty(yFlow)
            continue;
        end

        xFlow = linspace(0, 100, numel(yFlow));
        if showAllTrials
            flowTrials = sensorSummarySeries(iParticipant).flowTrials;
            trialColor = lightenColor(color, 0.55);
            for iTrial = 1:numel(flowTrials)
                currentTrial = flowTrials{iTrial};
                if isempty(currentTrial)
                    continue;
                end
                xTrial = linspace(0, 100, numel(currentTrial));
                plot(ax, xTrial, currentTrial, 'Color', trialColor, 'LineWidth', 0.8, 'LineStyle', '--', 'HandleVisibility', 'off');
            end
        elseif sensorSummarySeries(iParticipant).nFiles > 1 && ~isempty(yFlowStd)
            drawBand(ax, xFlow, yFlow, yFlowStd, color);
        end

        plot(ax, xFlow, yFlow, 'Color', color, 'LineWidth', 0.8, 'LineStyle', '--');
        if ~flowLegendAdded(iParticipant)
            yyaxis(legendSourceAx, 'right');
            legendCount = legendCount + 1;
            legendHandles(legendCount) = plot(legendSourceAx, nan, nan, ...
                'Color', color, 'LineWidth', 1.1, 'LineStyle', '--');
            legendLabels{legendCount} = sprintf('%s FFS', participantSeries(iParticipant).label);
            flowLegendAdded(iParticipant) = true;
        end
    end

    title(ax, sigName, 'FontSize', fsTitle, 'FontWeight', 'bold');

    yyaxis(ax, 'left');
    ylabel(ax, {'GRF'; ['(', sigUnit, ')']}, 'FontSize', fsLabel);

    yyaxis(ax, 'right');
    if mod(plotIdx, numCols) == 0 || plotIdx == height(plotTable)
        ylabel(ax, flowLabel, 'FontSize', fsLabel);
    else
        ax.YAxis(2).TickLabels = [];
    end

    if plotIdx > (height(plotTable) - numCols)
        xlabel(ax, 'Bottom turn duration (%)', 'FontSize', fsLabel);
    end

    ax.YAxis(1).Color = [0, 0, 0];
    ax.YAxis(2).Color = [0, 0, 0];
    ax.Box = 'off';
    ax.TickDir = 'out';
    ax.FontSize = fsAxes;
    ax.LineWidth = 0.5;
    grid(ax, 'on');
    ax.GridAlpha = 0.3;
end

if legendCount > 0
    legendHandles = legendHandles(1:legendCount);
    legendLabels = legendLabels(1:legendCount);
    lgd = legend(legendSourceAx, legendHandles, legendLabels, ...
        'Orientation', 'horizontal', 'FontSize', fsAxes, 'Box', 'off');
    lgd.Layout.Tile = 'north';
    lgd.NumColumns = min(max(1, numParticipants), numel(legendLabels));
end

warningState = warning('query', 'MATLAB:print:ContentTypeImageSuggested');
warning('off', 'MATLAB:print:ContentTypeImageSuggested');
warningCleanup = onCleanup(@() warning(warningState));
exportgraphics(fig, [resName, '.eps'], ...
    'ContentType', 'vector', ...
    'Resolution', 600);

fprintf('Figure saved successfully as %s.eps at 600 DPI.\n', resName);

end


% Draws a shaded +/-std band (translucent fill) behind the mean curve on ax.
function drawBand(ax, xValues, meanCurve, stdCurve, color)
xValues = xValues(:).';
yUpper = (meanCurve(:) + stdCurve(:)).';
yLower = (meanCurve(:) - stdCurve(:)).';

fill(ax, [xValues, fliplr(xValues)], [yUpper, fliplr(yLower)], color, ...
    'FaceAlpha', 0.10, ...
    'EdgeColor', 'none', ...
    'HandleVisibility', 'off');
end


% Blends an RGB color toward white by blendFactor (0 = unchanged, 1 = white).
function lighterColor = lightenColor(color, blendFactor)
blendFactor = max(0, min(1, blendFactor));
lighterColor = color + (1 - color) * blendFactor;
end

% ======================================================================
%> @file @BIOROB2024/plotBezier.m
%> @brief Function to plot a cubic Bézier curve with adjustable skew and concavity.
%>
%> @authors Alexander Weiss
%> @date Sept, 2025
% ======================================================================

% ======================================================================
%> @brief Function to plot a cubic Bézier curve with adjustable skew and concavity.
%>
%> @details
%> This function generates and plots a Bézier curve between two points (p0 and p2).
%> The shape of the curve is defined by intermediate control points, which are
%> determined using skew and concavity parameters. 
%>
%> @param   p0       Double array: Starting point of the curve
%> @param   p2       Double array: End point of the curve
%> @param   skew1    Double: Skew parameter for the dorsi control point
%> @param   conc1    Double: Concavity parameter for the dorsi control point
%> @param   skew2    Double: Skew parameter for the plantar control point
%> @param   conc2    Double: Concavity parameter for the plantar control point
%>
% ======================================================================

function plotBezier(p0, p2, skew1, conc1, skew2, conc2)
% Parameters
% p0 = [0,0];          % start point
% p2 = [-15,100];          % end point
%
% % Curve 1 parameters
% skew1 = -0.8; conc1 = -0.4;
% % Curve 2 parameters
% skew2 = 0; conc2 = 0.4;

p1_1 = Gait2dc_HumoAnkle.findSkew(skew1, conc1, p2,p0);
p1_2 = Gait2dc_HumoAnkle.findSkew(skew2, conc2, p2,p0);

% Quadratic Bezier function
bezierQuad = @(t,P) (1-t).^2*P(1,:) + 2*(1-t).*t*P(2,:) + t.^2*P(3,:);

% Sample points
t = linspace(0,1,100);
C1 = arrayfun(@(tt) bezierQuad(tt,[p0;p1_1;p2]), t, 'UniformOutput', false);
C1 = cell2mat(C1');
C2 = arrayfun(@(tt) bezierQuad(tt,[p0;p1_2;p2]), t, 'UniformOutput', false);
C2 = cell2mat(C2');

% Plot
figure; hold on; %axis equal
plot(C1(:,1),C1(:,2),'r','LineWidth',2)
plot(C2(:,1),C2(:,2),'b','LineWidth',2)
plot([p0(1) p2(1)], [p0(2) p2(2)], 'k--') % baseline
legend('Dorsi','Plantar','Baseline')

end

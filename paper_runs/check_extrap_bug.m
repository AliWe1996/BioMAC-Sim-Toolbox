% How much does the extrapolation bug in Gait2dc_HumoAnkle.findPhaseExoMoment change the torque
% that was actually applied in the saved v2/v3 solutions? Compares, node by node, the model torque
% (state-weighted, as in the dynamics) with a corrected curve (Bezier inside [P0,P2], endpoint
% value outside, then the same saturation).
R = fileparts(fileparts(mfilename('fullpath'))); cd(R); addpath(genpath(R));
rows = table();
for v = ["v2","v3"]
    setenv('BIEXO_VARIANT', v); cfg = BiExoPaper.config();
    for i = 1:numel(cfg.participants)
        id = cfg.participants(i).id;
        for c = ["default","group","personal"]
            switch c
                case "default",  f = fullfile(cfg.paths.results, id, ['res_' id '_default.mat']);
                case "group",    f = fullfile(cfg.paths.results, id, ['res_cross_group_on_' id '.mat']);
                case "personal", f = fullfile(cfg.paths.results, id, ['res_cross_opt' id '_on_' id '.mat']);
            end
            if ~isfile(f), continue; end
            evalc('S = load(f); r = S.result;'); pr = r.problem; m = pr.model; X = r.X; N = pr.nNodes;
            Sx = X(pr.idx.states);
            iqr = strcmp(m.states.type,'q') & strcmp(m.states.name,'ankle_angle_r');
            iql = strcmp(m.states.type,'q') & strcmp(m.states.name,'ankle_angle_l');
            q = [Sx(iqr,1:N), Sx(iql,1:N)];
            ivr = strcmp(m.states.type,'qdot') & strcmp(m.states.name,'ankle_angle_r'); ivl = strcmp(m.states.type,'qdot') & strcmp(m.states.name,'ankle_angle_l');
            dq = [Sx(ivr,1:N), Sx(ivl,1:N)];
            st = pr.findExoState_atan(q, dq);
            bug = zeros(1,2*N); fix = bug;
            for n = 1:2*N
                bug(n) = -m.findExoMoment(q(n), st(:,n), [0;0], [0;0]);
                fix(n) = -fixedMoment(m, q(n), st(:,n));
            end
            bw = m.bodymass;
            d = abs(bug - fix)/bw;
            rows = [rows; table(v, string(id), c, max(d), mean(d), sum(d > 0.05), max(abs(fix))/bw, ...
                'VariableNames', {'variant','participant','controller','maxDiff_Nmkg','meanDiff_Nmkg','nNodesDiffOver005','peakFixed_Nmkg'})]; %#ok<AGROW>
            fprintf('%s %s %-8s max diff %.3f Nm/kg, nodes > 0.05: %d\n', v, id, c, max(d), sum(d > 0.05));
        end
    end
end
setenv('BIEXO_VARIANT','');
writetable(rows, fullfile(R,'paper_runs','logs','check_extrap_bug.csv'));
disp('CHECK DONE')

function M = fixedMoment(m, q, st)
Md = phase(m.P0dorsi, m.P2dorsi, m.P1dorsi, m.concavity(1), q);
Mp = phase(m.P0plantar, m.P2plantar, m.P1plantar, m.concavity(2), q);
if m.satEps > 0
    lo = min(m.P0dorsi(2), m.P2dorsi(2)); hi = max(m.P0dorsi(2), m.P2dorsi(2));
    Md = Gait2dc_HumoAnkle.smoothClamp(Md, 0, lo, hi, m.satEps);
    Mp = Gait2dc_HumoAnkle.smoothClamp(Mp, 0, lo, hi, m.satEps);
end
M = st(1)*-Md + st(2)*-Mp;
end

function M = phase(P0, P2, P1, conc, q)
% Bezier torque at ankle angle q, endpoint value outside [P0(1), P2(1)]
lo = min(P0(1), P2(1)); hi = max(P0(1), P2(1));
if q <= lo, M = ternary(P0(1) < P2(1), P0(2), P2(2)); return; end
if q >= hi, M = ternary(P0(1) < P2(1), P2(2), P0(2)); return; end
if conc == 0, u = (q - P0(1))/(P2(1) - P0(1));
else
    a = P0(1) - 2*P1(1) + P2(1); b = 2*P1(1) - 2*P0(1); c = P0(1) - q;
    if abs(a) < 1e-12, u = -c/b;
    else
        r = roots([a b c]); r = real(r(abs(imag(r)) < 1e-9)); r = r(r >= -1e-9 & r <= 1+1e-9);
        u = min(max(r(1),0),1);
    end
end
M = (1-u)^2*P0(2) + 2*u*(1-u)*P1(2) + u^2*P2(2);
end

function v = ternary(c, a, b)
if c, v = a; else, v = b; end
end

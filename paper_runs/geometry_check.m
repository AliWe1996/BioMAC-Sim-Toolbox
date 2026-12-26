% Compare the thesis controller geometry (BIOROB2024.findStartEndAngles) with the
% documented rule (onset at 30% GC, transition = max dorsiflexion - 5 deg, offset at toe-off)
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R));
for k = 1:7
    S = load(sprintf('results_final/Par%d/sim2_unpowered_walking.mat', k)); r = S.result; p = r.problem; X = r.X;
    [sa, ea] = BIOROB2024.findStartEndAngles(p, X);
    N = p.nNodes;
    iqr = find(strcmp(p.model.states.name,'ankle_angle_r'),1); iql = find(strcmp(p.model.states.name,'ankle_angle_l'),1);
    iFr = find(contains(p.model.states.name,'_r') & strcmp(p.model.states.type,'Fy'));
    iFl = find(contains(p.model.states.name,'_l') & strcmp(p.model.states.type,'Fy'));
    qfull = [X(p.idx.states(iqr,1:N)); X(p.idx.states(iql,1:N))]'; qfull = qfull(:)';  % WRONG order check below
    qR = [X(p.idx.states(iqr,1:N))', X(p.idx.states(iql,1:N))'];   % full right-leg cycle
    FR = [sum(X(p.idx.states(iFr,1:N)),1), sum(X(p.idx.states(iFl,1:N)),1)];
    on = round(0.3*2*N) + 1;
    toe = find(FR(N:end) < 0.03, 1) + N - 1;
    sa_new = qR(on); tr_new = max(qR) - deg2rad(5); ea_new = qR(toe);
    fprintf(['P%d thesis: onset %6.2f  trans %6.2f  offset %6.2f deg | documented rule: onset %6.2f (30%%GC)  ' ...
             'trans %6.2f  offset %6.2f (toe-off at %d%%GC) | stance end F<0.03 idx\n'], k, ...
        rad2deg(sa(1)), rad2deg(sa(2)), rad2deg(ea(2)), rad2deg(sa_new), rad2deg(tr_new), rad2deg(ea_new), round(100*(toe-1)/(2*N)));
    % where in the cycle do the thesis angles come from?
    [~, iOn] = min(abs(qR - sa(1))); [~, iOff] = min(abs(qR(N:end) - ea(2)));
    fprintf('      thesis onset matches qR at %d%%GC; thesis offset value matches qR at %d%%GC (second half)\n', ...
        round(100*(iOn-1)/(2*N)), round(100*(iOff+N-2)/(2*N)));
end
disp('GEOM DONE')

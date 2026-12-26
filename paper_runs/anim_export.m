% Export one participant's simulated gait (v3) for animation:
%  (1) OpenSim files per condition via Collocation.writeMotionToOsim (load with gait2d.osim)
%  (2) stick-figure joint coordinates per frame (gait2dc 'Stick'), pelvis translation removed
%  (3) ankle angle, exo torque and vertical GRF per frame (right leg)
% Participant from env BIEXO_ANIM_P (default P5). Output: results_paper_v3/animations/<P>/
setenv('BIEXO_VARIANT','v3');
R = fileparts(fileparts(mfilename('fullpath'))); cd(R); addpath(genpath(R));
cfg = BiExoPaper.config();
id = getenv('BIEXO_ANIM_P'); if isempty(id), id = 'P5'; end
out = fullfile(cfg.paths.results, 'animations', id); if ~exist(out,'dir'), mkdir(out); end
copyfile(fullfile(R,'src','model','gait2d_osim','osim_files','gait2d.osim'), out);
files = {'unpowered', fullfile(cfg.paths.results, id, 'sim2_unpowered.mat'); ...
         'default',   fullfile(cfg.paths.results, id, ['res_' id '_default.mat']); ...
         'group',     fullfile(cfg.paths.results, id, ['res_cross_group_on_' id '.mat']); ...
         'personal',  fullfile(cfg.paths.results, id, ['res_cross_opt' id '_on_' id '.mat'])};
S = table(); F = table();
for k = 1:size(files,1)
    c = files{k,1}; L = load(files{k,2}); r = L.result; pr = r.problem; m = pr.model; X = r.X; N = pr.nNodes;
    try
        pr.writeMotionToOsim(X, fullfile(out, sprintf('%s_%s', id, c)));
    catch ME
        fprintf('[%s] writeMotionToOsim: %s\n', c, ME.message);
    end
    % full cycle (mirror the symmetric half cycle as in Collocation.writeMovie)
    h = X(pr.idx.dur)/(pr.nNodesDur-1); dur = h*N;
    x = X(pr.idx.states(:,1:N))';
    ud = zeros(m.nStates,1); ud(m.idxForward) = 1;
    flip = repmat(m.idxSymmetry.xsign,1,N)'.*x(:,m.idxSymmetry.xindex) + repmat(ud,1,N)'*dur*X(pr.idx.speed);
    x = [x; flip]'; NN = 2*N;
    ipx = m.extractState('q','pelvis_tx');
    x(m.idxForward,:) = x(m.idxForward,:) - x(ipx,:);
    % stick coordinates
    for n = 1:NN
        [Rs, Ls] = gait2dc('Stick', x(:,n));
        nr = size(Rs,1); nl = size(Ls,1);
        S = [S; table(repmat(string(c),nr+nl,1), repmat(n,nr+nl,1), [repmat("R",nr,1); repmat("L",nl,1)], [(1:nr)'; (1:nl)'], ...
            [Rs(:,1); Ls(:,1)], [Rs(:,2); Ls(:,2)], 'VariableNames', {'condition','frame','side','point','x','y'})]; %#ok<AGROW>
    end
    % per-frame signals (right leg)
    iq = m.extractState('q','ankle_angle_r');
    ang = rad2deg(x(iq,:));
    if isa(pr,'Collocation_Humotech'), Me = pr.extractExoMomentPower(X); exo = -[Me(1,:), Me(2,:)]/m.bodymass; else, exo = zeros(1,NN); end
    iFr = find(contains(m.states.name,'_r') & strcmp(m.states.type,'Fy')); iFl = find(contains(m.states.name,'_l') & strcmp(m.states.type,'Fy'));
    xs = X(pr.idx.states(:,1:N));
    grf = [sum(xs(iFr,:),1), sum(xs(iFl,:),1)];
    F = [F; table(repmat(string(c),NN,1), (1:NN)', 100*(0:NN-1)'/NN, ang(:), exo(:), grf(:), repmat(2*dur,NN,1), ...
        'VariableNames', {'condition','frame','gc_pct','ankle_deg','exo_Nmkg','grfY_BW','cycle_s'})]; %#ok<AGROW>
    fprintf('[%s] %d frames\n', c, NN);
end
writetable(S, fullfile(out,'stick.csv')); writetable(F, fullfile(out,'signals.csv'));
disp('ANIM EXPORT DONE')

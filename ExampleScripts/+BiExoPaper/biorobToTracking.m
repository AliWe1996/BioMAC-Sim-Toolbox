function dataStruct = biorobToTracking(rawFile, templateFile, varMode)
%BIOROBTOTRACKING Convert a Queen's 'Anne_full_Data' file to a tracking struct.
%   Reproduces the conversion used for BioRob 2024 (validated against
%   Bio-Sim-Toolbox/data/BIOROB/P2_T1_Anne_full_Datatracking.mat):
%   hip = -opensim(:,3), knee = opensim(:,2), ankle = -opensim(:,1) (deg -> rad),
%   GRF_x = -forceplate(:,2), GRF_y = forceplate(:,3) (BW); left side = right
%   shifted by half a cycle; dur = mean stride time; speed from file.
%   varMode: 'sd'  -> var column holds the SD (as in the BioRob file)
%            'var' -> var column holds SD^2 (true variance, as in the thesis files)
r = load(rawFile);
T = load(templateFile); fn = fieldnames(T); dataStruct = T.(fn{1});
O = r.opensim_all_avg*pi/180; Os = r.opensim_all_std*pi/180;
F = r.forceplate_all_avg;     Fs = r.forceplate_all_std;
m.hip = -O(:,3); m.knee = O(:,2); m.ankle = -O(:,1); m.grfx = -F(:,2); m.grfy = F(:,3);
s.hip = Os(:,3); s.knee = Os(:,2); s.ankle = Os(:,1); s.grfx = Fs(:,2); s.grfy = Fs(:,3);
n = size(O,1); h = (n+1)/2; sh = [h:n, 2:h];   % left = right shifted by half a cycle
map = {'hip_flexion_r','hip',0; 'knee_angle_r','knee',0; 'ankle_angle_r','ankle',0; 'GRF_x_r','grfx',0; 'GRF_y_r','grfy',0; ...
       'hip_flexion_l','hip',1; 'knee_angle_l','knee',1; 'ankle_angle_l','ankle',1; 'GRF_x_l','grfx',1; 'GRF_y_l','grfy',1};
V = dataStruct.variables;
for i = 1:size(map,1)
    k = strcmp(V.name, map{i,1});
    mu = m.(map{i,2}); sd = s.(map{i,2});
    if map{i,3}, mu = mu(sh); sd = sd(sh); end
    V.mean{k} = mu;
    if strcmp(varMode,'var'), V.var{k} = sd.^2; else, V.var{k} = sd; end
end
V.mean{strcmp(V.name,'dur')} = mean(diff(r.time_stride));
V.mean{strcmp(V.name,'speed')} = r.speed;
dataStruct.variables = V;
dataStruct.subjectMass = r.pMass; dataStruct.subjectHeight = r.pHeight/100;
dataStruct.participantMass = r.pMass; dataStruct.participantHeight = r.pHeight/100;
[~, nm] = fileparts(rawFile);
dataStruct.subjectName = nm; dataStruct.studyName = 'BioRob 2024 (Queens University), converted by BiExoPaper.biorobToTracking';
end

%======================================================================
%> @file Sprinting/script2D_sprinting_Effort_Speed_Relationship.m
%> @brief Script for BT (Loeffelmann) to investigate relationship of effort
%> and speed
%>
%> @details
%> This script is used to create simulations with four different base
%> models (totalling 5 models each with varying muscle properties) to
%> investigate the effort speed relationship. This script calls the
%> function Sprinting/effortSpeedRel.m
%>
%>
%> @author Christopher Loeffelmann
%> @date May, 2021
%======================================================================
clear all
close all
clc
%% Settings

% Please specify the path to your repository
path2repo = '/Users/alexanderweiss/Documents/Code/BioMAC-Sim-Toolbox-Surfing/';



% Get date
dateString = datestr(date, 'yyyy_mm_dd');

%%

modelFile      = 'gait2dc_par_double_strength.xls';
%% Initalization
%calculate effort weight (0.0001 to 100; -4 : 1000)
height = {2.00};%{1.60, 1.70, 1.80, 1.90};
weight = {85};%{55.25, 62.5, 70, 78};

mod1 = Gait2dc(modelFile, height{1}, weight{1});
% mod2 = Gait2dc(modelFile, height{2}, weight{2});
% mod3 = Gait2dc(modelFile, height{3}, weight{3});
% mod4 = Gait2dc(modelFile, height{4}, weight{4});
% 
% coll = {mod1, mod2, mod3, mod4};
coll = {mod1};%

effortW = {1};%{0, 0.0001, 0.001, 0.01, 0.1, 1, 10, 100, 1000, 10000};

%parfor m = 1:5
    
modelNr = 1;%int2str(m);

    
output = IntroductionExamples.effortSpeedRel(path2repo, dateString, coll, height, modelNr, 3,  effortW);
    
    
%
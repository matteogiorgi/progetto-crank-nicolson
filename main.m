% MAIN  Punto di ingresso del progetto: test ed esperimenti.
%
% Si lancia dalla radice del progetto:
% MATLAB: >> main
% Octave: $ octave --no-gui main.m

clear;
close all;
radice = fileparts(mfilename('fullpath'));
addpath(fullfile(radice, 'src'), fullfile(radice, 'test'), fullfile(radice, 'exp'));

test_tutti();

exp01_convergenza();
exp02_greche();
exp03_binaria();
exp04_efficienza();
exp05_rannacher();
exp06_esplicito();

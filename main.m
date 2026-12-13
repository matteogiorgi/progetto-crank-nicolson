% MAIN  Punto di ingresso del progetto: test ed esperimenti.
%
% Si lancia dalla radice del progetto:
% MATLAB: >> main
% Octave: $ octave --no-gui main.m
%
% L'output viene anche salvato in relazione/output-main.txt (con diary),
% da cui genera_tabelle.py produce le tabelle della relazione.

clear;
close all;
radice = fileparts(mfilename('fullpath'));
addpath(fullfile(radice, 'src'), fullfile(radice, 'test'), fullfile(radice, 'exp'));

uscita = fullfile(radice, 'relazione', 'output-main.txt');
if exist(uscita, 'file')
    delete(uscita);  % diary aggiunge in coda: si riparte da un file vuoto
end
diary(uscita);

try
    test_tutti();

    exp01_convergenza();
    exp02_greche();
    exp03_binaria();
    exp04_efficienza();
    exp05_rannacher();
    exp06_esplicito();
catch err
    diary off;
    rethrow(err);
end
diary off;

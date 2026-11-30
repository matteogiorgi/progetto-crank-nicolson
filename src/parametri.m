function par = parametri()
    % PARAMETRI  Dati del problema test (gli stessi di dati.m del laboratorio).
    %
    % par = parametri()
    %
    % Campi di par:
    % S0  prezzo corrente del sottostante
    % E   strike
    % sig volatilita'
    % r   tasso di interesse privo di rischio
    % q   rateo di dividendo (qdiv nel laboratorio)
    % T   tempo alla scadenza (T - t0 nel laboratorio, con t0 = 0)

    par.S0 = 100;
    par.E = 100;
    par.sig = 0.3;
    par.r = 0.05;
    par.q = 0.03;
    par.T = 1;
end

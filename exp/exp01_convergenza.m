function exp01_convergenza()
    % EXP01_CONVERGENZA  Ordini di convergenza di implicito, CN e CN + Rannacher.
    %
    % E' la versione theta di convergenzafd.m del laboratorio, sulla stessa call
    % europea (parametri.m, Smax = 4E, strike su un nodo).
    %
    % Parte 1, errore in tempo: NS grande (errore in S trascurabile), Nt che
    % raddoppia. Attesi rapporti ~2 per l'implicito, ~4 per CN.
    % Parte 2, errore in S: Nt grande, NS che raddoppia. Attesi rapporti ~4
    % per tutti gli schemi (le derivate in S sono le stesse).
    %
    % Stampa le tabelle e salva fig/exp01_tempo.png e fig/exp01_spazio.png.

    par = parametri();
    Smax = 4 * par.E;
    nomi = {'implicito', 'Crank-Nicolson', 'CN + Rannacher'};
    schemi = struct('nome', nomi, 'theta', {1, 0.5, 0.5}, 'nRann', {0, 0, 2});
    ns = numel(schemi);

    %% Parte 1: convergenza in tempo
    NS = 100001;  % dS = 0.004
    NtV = [26, 51, 101, 201, 401, 801];
    eT = zeros(numel(NtV), ns);
    for j = 1:numel(NtV)
        for s = 1:ns
            sc = schemi(s);
            [Sv, U] = risolvi_theta('call', par, NS, NtV(j), Smax, sc.theta, sc.nRann);
            [~, eT(j, s)] = errore_griglia(Sv, U, bs_esatta('call', Sv, par), par.S0);
        end
    end
    dtV = par.T ./ (NtV - 1);
    stampa_tabella(sprintf('Errore in S0 contro dt (NS = %d)', NS), 'Nt', NtV, eT, {schemi.nome});

    f = figure('visible', 'off');
    loglog(dtV, eT, 'o-', 'LineWidth', 1.2);
    hold on;
    loglog(dtV, eT(end, 1) * (dtV / dtV(end)), 'k--');  % pendenza 1
    loglog(dtV, eT(end - 2, 3) * (dtV / dtV(end - 2)).^2, 'k:');  % pendenza 2
    grid on;
    xlabel('\Delta t');
    ylabel('errore in S_0');
    legend([{schemi.nome}, {'pendenza 1', 'pendenza 2'}], 'Location', 'southeast');
    title(sprintf('Convergenza in tempo (N_S = %d)', NS));
    salva_figura(f, 'exp01_tempo.png');

    %% Parte 2: convergenza in S
    Nt = 2001;
    NSV = [101, 201, 401, 801];  % strike su un nodo: (NS - 1) multiplo di 4
    eS = zeros(numel(NSV), ns);
    for j = 1:numel(NSV)
        for s = 1:ns
            sc = schemi(s);
            [Sv, U] = risolvi_theta('call', par, NSV(j), Nt, Smax, sc.theta, sc.nRann);
            [~, eS(j, s)] = errore_griglia(Sv, U, bs_esatta('call', Sv, par), par.S0);
        end
    end
    dSV = Smax ./ (NSV - 1);
    stampa_tabella(sprintf('Errore in S0 contro dS (Nt = %d)', Nt), 'NS', NSV, eS, {schemi.nome});

    f = figure('visible', 'off');
    loglog(dSV, eS, 'o-', 'LineWidth', 1.2);
    hold on;
    loglog(dSV, eS(end, 3) * (dSV / dSV(end)).^2, 'k:');
    grid on;
    xlabel('\Delta S');
    ylabel('errore in S_0');
    legend([{schemi.nome}, {'pendenza 2'}], 'Location', 'southeast');
    title(sprintf('Convergenza in S (N_t = %d)', Nt));
    salva_figura(f, 'exp01_spazio.png');
end

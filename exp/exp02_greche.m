function exp02_greche()
    % EXP02_GRECHE  Delta e Gamma sulla griglia: implicito, CN, CN + Rannacher.
    %
    % Call europea di parametri.m, Smax = 4E. Delta e Gamma si calcolano dalla
    % soluzione con differenze centrate (greche_griglia.m) e si confrontano con
    % le formule chiuse. L'errore e' il massimo su [E/2, 3E/2].
    %
    % Parte 1, profili: Gamma intorno allo strike su una griglia con pochi
    % passi temporali grandi (NS = 801, Nt = 51).
    % Parte 2, raffinamento in S a Nt fisso: dt/dS^2 cresce e CN peggiora.
    % Accanto all'errore si stampa |g|^(Nt-1), lo smorzamento previsto per le
    % alte frequenze vicino allo strike, con g = (1 - x)/(1 + x) e
    % x = sig^2 E^2 dt / dS^2 (fattore di amplificazione di CN).
    % Parte 3, raffinamento con dt proporzionale a dS: tutti convergono.
    %
    % Salva fig/exp02_profili.png e fig/exp02_raffinamento.png.

    par = parametri();
    E = par.E;
    Smax = 4 * E;
    nomi = {'implicito', 'Crank-Nicolson', 'CN + Rannacher'};
    schemi = struct('nome', nomi, 'theta', {1, 0.5, 0.5}, 'nRann', {0, 0, 2});
    ns = numel(schemi);

    %% Parte 1: profili del Gamma
    NS = 801;
    Nt = 51;
    f = figure('visible', 'off', 'Position', [100, 100, 1200, 380]);
    for s = 1:ns
        sc = schemi(s);
        [Sv, U] = risolvi_theta('call', par, NS, Nt, Smax, sc.theta, sc.nRann);
        [~, G] = greche_griglia(Sv, U);
        [~, ~, Ge] = bs_esatta('call', Sv, par);
        k = Sv >= 0.7 * E & Sv <= 1.3 * E;
        subplot(1, ns, s);
        plot(Sv(k), G(k), '-', 'LineWidth', 1.0);
        hold on;
        plot(Sv(k), Ge(k), 'k--', 'LineWidth', 1.2);
        grid on;
        xlabel('S');
        ylabel('\Gamma');
        title(sc.nome);
        if s == 1
            legend('griglia', 'esatto', 'Location', 'south');
        end
    end
    salva_figura(f, 'exp02_profili.png');

    %% Parte 2: raffinamento in S con Nt fisso
    Nt = 51;
    NSV = [101, 201, 401, 801, 1601];
    eG = zeros(numel(NSV), ns);
    smorz = zeros(numel(NSV), 1);
    for j = 1:numel(NSV)
        for s = 1:ns
            [~, eG(j, s)] = errori_greche(par, NSV(j), Nt, Smax, schemi(s));
        end
        dS = Smax / (NSV(j) - 1);
        x = par.sig^2 * E^2 * (par.T / (Nt - 1)) / dS^2;
        smorz(j) = abs((1 - x) / (1 + x))^(Nt - 1);
    end
    titolo = sprintf('Errore sul Gamma, raffinamento in S (Nt = %d)', Nt);
    stampa_tabella(titolo, 'NS', NSV, eG, nomi);
    fprintf('\n%6s %12s %12s\n', 'NS', 'dt/dS^2', '|g|^(Nt-1)');
    for j = 1:numel(NSV)
        dS = Smax / (NSV(j) - 1);
        fprintf('%6d %12.3e %12.3e\n', NSV(j), (par.T / (Nt - 1)) / dS^2, smorz(j));
    end

    f = figure('visible', 'off');
    dSV = Smax ./ (NSV - 1);
    loglog(dSV, eG, 'o-', 'LineWidth', 1.2);
    hold on;
    [~, ~, Ge] = bs_esatta('call', E, par);
    loglog(dSV, Ge + 0 * dSV, 'k:');  % Gamma esatto nello strike, per scala
    grid on;
    set(gca, 'XDir', 'reverse');  % da sinistra a destra la griglia si raffina
    xlabel('\Delta S');
    ylabel('errore massimo sul \Gamma');
    legend([nomi, {'\Gamma(E) esatto'}], 'Location', 'northwest');
    title(sprintf('Raffinamento in S con N_t = %d fisso', Nt));
    salva_figura(f, 'exp02_raffinamento.png');

    %% Parte 3: raffinamento con dt proporzionale a dS
    NSV = [101, 201, 401, 801, 1601];
    eD = zeros(numel(NSV), ns);
    eG = zeros(numel(NSV), ns);
    for j = 1:numel(NSV)
        Nt = (NSV(j) - 1) / 4 + 1;
        for s = 1:ns
            [eD(j, s), eG(j, s)] = errori_greche(par, NSV(j), Nt, Smax, schemi(s));
        end
    end
    titolo = 'Errore sul Delta, Nt - 1 = (NS - 1)/4';
    stampa_tabella(titolo, 'NS', NSV, eD, nomi);
    titolo = 'Errore sul Gamma, Nt - 1 = (NS - 1)/4';
    stampa_tabella(titolo, 'NS', NSV, eG, nomi);
end

function [eD, eG] = errori_greche(par, NS, Nt, Smax, sc)
    % errore massimo su Delta e Gamma nei nodi con E/2 <= S <= 3E/2
    [Sv, U] = risolvi_theta('call', par, NS, Nt, Smax, sc.theta, sc.nRann);
    [D, G] = greche_griglia(Sv, U);
    [~, De, Ge] = bs_esatta('call', Sv, par);
    k = Sv >= 0.5 * par.E & Sv <= 1.5 * par.E;
    eD = max(abs(D(k) - De(k)));
    eG = max(abs(G(k) - Ge(k)));
end

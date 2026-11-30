function exp05_rannacher()
    % EXP05_RANNACHER  Quanti passi di Rannacher servono? nR = 0, 1, 2, 3, 4, 8.
    %
    % Crank-Nicolson in cui i primi nR passi sono sostituiti, ciascuno, da due
    % mezzi passi impliciti. Si confrontano i valori di nR su call e binaria
    % di parametri.m, Smax = 4E.
    %
    % Parte 1, regime critico (NS = 1601, Nt = 51): errore massimo su
    % [E/2, 3E/2] di prezzo, Delta e Gamma per ogni nR.
    % Parte 2, dt proporzionale a dS: errore della binaria in S0 = E, per
    % vedere se nR cambia l'ordine.
    %
    % Salva fig/exp05_rannacher.png.

    par = parametri();
    E = par.E;
    Smax = 4 * E;
    nRV = [0, 1, 2, 3, 4, 8];
    nn = numel(nRV);
    nomiR = arrayfun(@(n) sprintf('nR = %d', n), nRV, 'UniformOutput', false);

    %% Parte 1: errori nel regime critico
    NS = 1601;
    Nt = 51;
    tipi = {'call', 'binaria'};
    eG = zeros(nn, numel(tipi));
    for q = 1:numel(tipi)
        e = zeros(nn, 3);
        for j = 1:nn
            [Sv, U] = risolvi_theta(tipi{q}, par, NS, Nt, Smax, 0.5, nRV(j));
            [D, G] = greche_griglia(Sv, U);
            [Ue, De, Ge] = bs_esatta(tipi{q}, Sv, par);
            k = Sv >= 0.5 * E & Sv <= 1.5 * E;
            e(j, :) = [max(abs(U(k) - Ue(k))), max(abs(D(k) - De(k))), max(abs(G(k) - Ge(k)))];
        end
        eG(:, q) = e(:, 3);
        fprintf('\n%s, NS = %d, Nt = %d: errore massimo su [E/2, 3E/2]\n', tipi{q}, NS, Nt);
        fprintf('%6s %12s %12s %12s\n', 'nR', 'prezzo', 'Delta', 'Gamma');
        for j = 1:nn
            fprintf('%6d %12.3e %12.3e %12.3e\n', nRV(j), e(j, 1), e(j, 2), e(j, 3));
        end
    end

    f = figure('visible', 'off');
    semilogy(nRV, eG, 'o-', 'LineWidth', 1.2);
    grid on;
    xlabel('n_R (passi sostituiti da due mezzi passi impliciti)');
    ylabel('errore massimo sul \Gamma');
    legend(tipi, 'Location', 'northeast');
    title(sprintf('Rannacher, N_S = %d, N_t = %d', NS, Nt));
    salva_figura(f, 'exp05_rannacher.png');

    %% Parte 2: ordine con dt proporzionale a dS
    NSV = [201, 401, 801, 1601];
    e0 = zeros(numel(NSV), nn);
    for i = 1:numel(NSV)
        Nt = (NSV(i) - 1) / 4 + 1;
        for j = 1:nn
            [Sv, U] = risolvi_theta('binaria', par, NSV(i), Nt, Smax, 0.5, nRV(j));
            [~, e0(i, j)] = errore_griglia(Sv, U, bs_esatta('binaria', Sv, par), par.S0);
        end
    end
    titolo = 'Binaria, errore in S0 = E, Nt - 1 = (NS - 1)/4';
    stampa_tabella(titolo, 'NS', NSV, e0, nomiR);
end

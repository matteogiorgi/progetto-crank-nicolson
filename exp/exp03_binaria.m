function exp03_binaria()
    % EXP03_BINARIA  Opzione binaria (payoff discontinuo): CN contro CN + Rannacher.
    %
    % Cash-or-nothing call di parametri.m (paga 1 se S > E), Smax = 4E. Con il
    % payoff discontinuo le oscillazioni di CN compaiono gia' sul prezzo, non
    % solo sul Gamma come per la call (exp02_greche.m).
    %
    % Nello strike le oscillazioni quasi si annullano, quindi l'errore in S0 = E
    % non le vede: nelle parti 1 e 2 si misura l'errore massimo su [E/2, 3E/2].
    %
    % Parte 1, profili: prezzo e Delta intorno allo strike (NS = 1601, Nt = 51).
    % Parte 2, raffinamento in S a Nt fisso: errore massimo su prezzo e Delta.
    % Parte 3, valore del payoff nel nodo S = E: 1/2 (media sulla cella, il
    % default di risolvi_theta.m) contro 0, con dt proporzionale a dS.
    %
    % Salva fig/exp03_profili.png e fig/exp03_raffinamento.png.

    par = parametri();
    E = par.E;
    Smax = 4 * E;
    nomi = {'implicito', 'Crank-Nicolson', 'CN + Rannacher'};
    schemi = struct('nome', nomi, 'theta', {1, 0.5, 0.5}, 'nRann', {0, 0, 2});
    ns = numel(schemi);

    %% Parte 1: profili di prezzo e Delta
    NS = 1601;
    Nt = 51;
    f = figure('visible', 'off', 'Position', [100, 100, 1200, 700]);
    for s = 1:ns
        sc = schemi(s);
        [Sv, U] = risolvi_theta('binaria', par, NS, Nt, Smax, sc.theta, sc.nRann);
        D = greche_griglia(Sv, U);
        [Ue, De] = bs_esatta('binaria', Sv, par);
        k = Sv >= 0.8 * E & Sv <= 1.2 * E;
        subplot(2, ns, s);
        plot(Sv(k), U(k), '-', Sv(k), Ue(k), 'k--', 'LineWidth', 1.0);
        grid on;
        xlabel('S');
        ylabel('V');
        title(sc.nome);
        if s == 1
            legend('griglia', 'esatto', 'Location', 'northwest');
        end
        subplot(2, ns, ns + s);
        plot(Sv(k), D(k), '-', Sv(k), De(k), 'k--', 'LineWidth', 1.0);
        grid on;
        xlabel('S');
        ylabel('\Delta');
    end
    salva_figura(f, 'exp03_profili.png');

    %% Parte 2: raffinamento in S con Nt fisso
    Nt = 51;
    NSV = [101, 201, 401, 801, 1601, 3201];
    eV = zeros(numel(NSV), ns);
    eD = zeros(numel(NSV), ns);
    for j = 1:numel(NSV)
        for s = 1:ns
            [eV(j, s), eD(j, s)] = errori_vicino(par, NSV(j), Nt, Smax, schemi(s));
        end
    end
    titolo = sprintf('Errore massimo sul prezzo in [E/2, 3E/2] (Nt = %d)', Nt);
    stampa_tabella(titolo, 'NS', NSV, eV, nomi);
    titolo = sprintf('Errore massimo sul Delta in [E/2, 3E/2] (Nt = %d)', Nt);
    stampa_tabella(titolo, 'NS', NSV, eD, nomi);

    f = figure('visible', 'off');
    dSV = Smax ./ (NSV - 1);
    loglog(dSV, eV, 'o-', 'LineWidth', 1.2);
    grid on;
    set(gca, 'XDir', 'reverse');  % da sinistra a destra la griglia si raffina
    xlabel('\Delta S');
    ylabel('errore massimo sul prezzo');
    legend(nomi, 'Location', 'northwest');
    title(sprintf('Binaria, raffinamento in S con N_t = %d fisso', Nt));
    salva_figura(f, 'exp03_raffinamento.png');

    %% Parte 3: payoff nel nodo dello strike, 1/2 contro 0
    NSV = [101, 201, 401, 801, 1601];
    casi = {
        1, 0.5
        0.5, 0.5
        0.5, 0
    };  % {theta, binNodo}, tutti con Rannacher
    nomiCasi = {'implicito, nodo 1/2', 'CN + R, nodo 1/2', 'CN + R, nodo 0'};
    e0 = zeros(numel(NSV), size(casi, 1));
    for j = 1:numel(NSV)
        Nt = (NSV(j) - 1) / 4 + 1;
        for c = 1:size(casi, 1)
            p = par;
            p.binNodo = casi{c, 2};
            th = casi{c, 1};
            [Sv, U] = risolvi_theta('binaria', p, NSV(j), Nt, Smax, th, 2 * (th < 1));
            [~, e0(j, c)] = errore_griglia(Sv, U, bs_esatta('binaria', Sv, par), par.S0);
        end
    end
    titolo = 'Errore in S0 = E, Nt - 1 = (NS - 1)/4';
    stampa_tabella(titolo, 'NS', NSV, e0, nomiCasi);
end

function [eV, eD] = errori_vicino(par, NS, Nt, Smax, sc)
    % errore massimo su prezzo e Delta nei nodi con E/2 <= S <= 3E/2
    [Sv, U] = risolvi_theta('binaria', par, NS, Nt, Smax, sc.theta, sc.nRann);
    D = greche_griglia(Sv, U);
    [Ue, De] = bs_esatta('binaria', Sv, par);
    k = Sv >= 0.5 * par.E & Sv <= 1.5 * par.E;
    eV = max(abs(U(k) - Ue(k)));
    eD = max(abs(D(k) - De(k)));
end

function exp06_esplicito()
    % EXP06_ESPLICITO  Stabilita' dello schema esplicito (theta = 0).
    %
    % Call europea di parametri.m, Smax = 4E. Lo schema esplicito moltiplica a
    % ogni passo per B = I + dt L, ed e' stabile se il raggio spettrale di B
    % non supera 1, cioe' se dt <= 2 / |lambda_min(L)|. Si confronta questa
    % soglia (calcolata con eig sulla matrice dei nodi interni) con due stime:
    % - locale nello strike: x = sig^2 E^2 dt / dS^2 <= 1;
    % - su Smax, dove il coefficiente di diffusione e' massimo:
    % sig^2 Smax^2 dt / dS^2 <= 1.
    %
    % Parte 1 (NS = 101): errore massimo e in S0 al variare di Nt, raggio
    % spettrale rho e crescita rho^(Nt - 1); profilo dell'errore di un run
    % instabile confrontato con l'autovettore di lambda_min.
    % Parte 2 (NS = 101, ..., 801): le tre soglie, il primo Nt con errore
    % massimo sotto 1 (cercato per bisezione) e il confronto, a NS fisso, fra
    % l'esplicito al limite di stabilita' e CN + Rannacher con
    % Nt - 1 = (NS - 1)/4. La bisezione parte dall'ultimo Nt con crescita
    % teorica rho^(Nt - 1) >= 1e20, per non ripetere run lunghi inutili.
    %
    % Salva fig/exp06_esplicito.png.

    par = parametri();
    E = par.E;
    Smax = 4 * E;

    %% Parte 1: NS = 101, Nt variabile
    NS = 101;
    S = info_griglia(par, NS, Smax);
    NtV = [50:10:800, 806, 807, 820:20:1000];
    n = numel(NtV);
    eMax = zeros(n, 1);
    eS0 = zeros(n, 1);
    rho = zeros(n, 1);
    for j = 1:n
        [Sv, U] = risolvi_theta('call', par, NS, NtV(j), Smax, 0);
        [eMax(j), eS0(j)] = errore_griglia(Sv, U, bs_esatta('call', Sv, par), par.S0);
        rho(j) = raggio(S.lam, par.T / (NtV(j) - 1));
    end

    fprintf('\nEsplicito, call, NS = %d: soglie su Nt\n', NS);
    fprintf('  strike (x <= 1):          Nt >= %.1f\n', S.NtLoc);
    fprintf('  Smax:                     Nt >= %.1f\n', S.NtMax);
    fprintf('  raggio spettrale (esatta): Nt >= %.1f\n', S.NtRho);
    intest = {'Nt', 'rho', 'rho^(Nt-1)', 'err. max', 'err. S0', 'S(err.max)'};
    fprintf('\n%6s %10s %12s %12s %12s %10s\n', intest{:});
    mostra = [60, 200, 400, 600, 700, 750, 780, 790, 800, 806, 807, 900, 1000];
    for Nt = mostra
        j = find(NtV == Nt);
        [Sv, U] = risolvi_theta('call', par, NS, Nt, Smax, 0);
        [~, im] = max(abs(U - bs_esatta('call', Sv, par)));
        riga = [Nt, rho(j), rho(j)^(Nt - 1), eMax(j), eS0(j), Sv(im)];
        fprintf('%6d %10.6f %12.3e %12.3e %12.3e %10g\n', riga);
    end

    % profilo di un run instabile vicino alla soglia
    NtProf = 780;
    [Sv, U] = risolvi_theta('call', par, NS, NtProf, Smax, 0);
    eProf = abs(U - bs_esatta('call', Sv, par));
    v = zeros(NS, 1);
    v(2:NS - 1) = abs(S.vMin);
    v = v * max(eProf) / max(v);  % autovettore scalato sul massimo dell'errore
    [~, iv] = max(v);
    fprintf('\nAutovettore di lambda_min: massimo in S = %g, ', Sv(iv));
    fprintf('modulo relativo in S = E: %.1e\n', v(Sv == E) / max(v));

    % gli errori coprono 200 ordini di grandezza: si disegna log10 su asse
    % lineare (le etichette dell'asse logaritmico di Octave si sovrappongono)
    f = figure('visible', 'off', 'Position', [100, 100, 1000, 400]);
    subplot(1, 2, 1);
    plot(NtV, log10(eMax), 'o-', NtV, log10(eS0), 's-', 'MarkerSize', 3);
    hold on;
    yl = [-3, 200];
    plot([S.NtLoc, S.NtLoc], yl, 'k:');
    plot([S.NtMax, S.NtMax], yl, 'k--');
    plot([S.NtRho, S.NtRho], yl, 'k-');
    ylim(yl);
    grid on;
    set(gca, 'FontSize', 11);
    xlabel('N_t');
    ylabel('log_{10} errore');
    voci = {'massimo', 'in S_0 = E', 'soglia nello strike', 'stima su S_{max}', 'soglia esatta'};
    legend(voci, 'Location', 'northeast');
    title(sprintf('Esplicito, N_S = %d', NS));
    subplot(1, 2, 2);
    plot(Sv, log10(max(eProf, 1e-20)), 'o-', 'MarkerSize', 3);
    hold on;
    plot(Sv, log10(max(v, 1e-20)), '-');
    ylim([-20, 16]);
    grid on;
    set(gca, 'FontSize', 11);
    xlabel('S');
    ylabel('log_{10} |errore|');
    voci = {sprintf('errore, N_t = %d', NtProf), 'autovettore di \lambda_{min} (scalato)'};
    legend(voci, 'Location', 'northwest');
    title('Dove nasce l''instabilita''');
    salva_figura(f, 'exp06_esplicito.png');

    %% Parte 2: soglie al variare di NS, e costo dell'esplicito
    NSV = [101, 201, 401, 801];
    m = numel(NSV);
    soglie = zeros(m, 4);  % strike, Smax, esatta, primo Nt con errore max < 1
    conf = zeros(m, 6);  % esplicito: Nt, errore, tempo; CN + R: Nt, errore, tempo
    for i = 1:m
        S = info_griglia(par, NSV(i), Smax);
        soglie(i, 1:3) = [S.NtLoc, S.NtMax, S.NtRho];
        % estremo sinistro della bisezione: l'ultimo Nt con crescita teorica
        % rho^(Nt - 1) >= 1e20, sicuramente instabile (controllato in
        % primo_stabile)
        NtC = (ceil(S.NtLoc):floor(S.NtRho))';
        cresc = zeros(size(NtC));
        for j = 1:numel(NtC)
            cresc(j) = (NtC(j) - 1) * log10(raggio(S.lam, par.T / (NtC(j) - 1)));
        end
        lo = NtC(find(cresc >= 20, 1, 'last'));
        soglie(i, 4) = primo_stabile(par, NSV(i), Smax, lo, ceil(S.NtRho));
        NtEsp = ceil(S.NtRho);
        [eE, tE] = misura(par, NSV(i), NtEsp, Smax, 0, 0);
        NtCN = (NSV(i) - 1) / 4 + 1;
        [eC, tC] = misura(par, NSV(i), NtCN, Smax, 0.5, 2);
        conf(i, :) = [NtEsp, eE, tE, NtCN, eC, tC];
    end

    fprintf('\nEsplicito, call: soglie su Nt (stabile se Nt >= soglia)\n');
    intest = {'NS', 'strike', 'Smax', 'esatta', 'err.max<1', 'esatta/Smax', 'esatta/strike'};
    fprintf('%6s %10s %10s %10s %10s %12s %12s\n', intest{:});
    for i = 1:m
        rapp = [soglie(i, 3) / soglie(i, 2), soglie(i, 3) / soglie(i, 1)];
        fprintf('%6d %10.1f %10.1f %10.1f %10d %12.3f %12.1f\n', NSV(i), soglie(i, :), rapp);
    end

    fprintf('\nEsplicito al limite di stabilita'' e CN + Rannacher (nR = 2), ');
    fprintf('errore massimo su [E/2, 3E/2]\n');
    intest = {'NS', 'Nt', 'errore', 'tempo', 'Nt', 'errore', 'tempo'};
    fprintf('%6s | %8s %11s %9s | %8s %11s %9s\n', intest{:});
    for i = 1:m
        fprintf('%6d | %8d %11.3e %9.4f | %8d %11.3e %9.4f\n', NSV(i), conf(i, :));
    end
end

function S = info_griglia(par, NS, Smax)
    % autovalori di L sui nodi interni e soglie di stabilita' su Nt
    dS = Smax / (NS - 1);
    Sv = (0:NS - 1)' * dS;
    g = par.r - par.q;
    al = 0.5 * par.sig^2 * Sv.^2 / dS^2 - 0.5 * g * Sv / dS;
    be = -par.sig^2 * Sv.^2 / dS^2 - par.r;
    ga = 0.5 * par.sig^2 * Sv.^2 / dS^2 + 0.5 * g * Sv / dS;
    i = (2:NS - 1)';
    colL = [vertcat(al(i(2:end)), 0), be(i), vertcat(0, ga(i(1:end - 1)))];
    L = full(spdiags(colL, -1:1, NS - 2, NS - 2));
    [V, D] = eig(L);
    % al_i ga_i > 0: L e' simile a una matrice simmetrica, autovalori reali
    S.lam = real(diag(D));
    [lamMin, j] = min(S.lam);
    S.vMin = real(V(:, j));
    S.NtLoc = par.sig^2 * (par.E / dS)^2 * par.T + 1;
    S.NtMax = par.sig^2 * (Smax / dS)^2 * par.T + 1;
    S.NtRho = par.T * abs(lamMin) / 2 + 1;
end

function r = raggio(lam, dt)
    % raggio spettrale di B = I + dt L
    r = max(abs(1 + dt * lam));
end

function Nt = primo_stabile(par, NS, Smax, lo, hi)
    % primo Nt in (lo, hi] con errore massimo < 1, per bisezione; si assume
    % che con lo l'errore superi 1 e con hi no
    if errore_max(par, NS, lo, Smax) < 1 || errore_max(par, NS, hi, Smax) >= 1
        error('exp06: bisezione non inizializzata correttamente (NS = %d)', NS);
    end
    while hi - lo > 1
        mid = floor((lo + hi) / 2);
        if errore_max(par, NS, mid, Smax) < 1
            hi = mid;
        else
            lo = mid;
        end
    end
    Nt = hi;
end

function e = errore_max(par, NS, Nt, Smax)
    % errore massimo sulla griglia; Inf se il run e' andato in overflow
    % (errore_griglia scarterebbe i NaN prodotti da Inf - Inf)
    [Sv, U] = risolvi_theta('call', par, NS, Nt, Smax, 0);
    if any(~isfinite(U))
        e = Inf;
    else
        e = errore_griglia(Sv, U, bs_esatta('call', Sv, par), par.S0);
    end
end

function [e, t] = misura(par, NS, Nt, Smax, theta, nRann)
    % errore massimo su [E/2, 3E/2] e tempo: minimo su 3 esecuzioni, ma
    % una sola se il run dura piu' di 0,5 s (come in exp04)
    t = Inf;
    k = 0;
    while k == 0 || (k < 3 && t < 0.5)
        tic;
        [Sv, U] = risolvi_theta('call', par, NS, Nt, Smax, theta, nRann);
        t = min(t, toc);
        k = k + 1;
    end
    k = Sv >= 0.5 * par.E & Sv <= 1.5 * par.E;
    Ue = bs_esatta('call', Sv, par);
    e = max(abs(U(k) - Ue(k)));
end

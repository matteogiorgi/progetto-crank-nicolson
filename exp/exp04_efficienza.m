function exp04_efficienza()
    % EXP04_EFFICIENZA  Errore contro tempo di calcolo: implicito, CN, CN + Rannacher.
    %
    % Call europea di parametri.m, Smax = 4E. Per ogni schema si provano tutte
    % le combinazioni di NS e Nt di una griglia di valori e si tiene la
    % frontiera di Pareto: per ogni tempo, il minimo errore ottenibile con un
    % tempo non superiore. Cosi' ogni schema e' giudicato con le griglie che gli
    % convengono di piu', senza fissare a priori il legame fra Nt e NS.
    %
    % Errori: massimo su [E/2, 3E/2] del prezzo e del Gamma.
    % Tempo: minimo su nRip esecuzioni (tic/toc) dell'intero risolvi_theta; i
    % run piu' lunghi di tRip si eseguono una volta sola (li' il rumore del
    % timer e' trascurabile).
    % Nt arriva a 25601 solo per l'implicito: per CN l'errore raggiunge quello
    % in S (NS <= 3201) gia' con Nt = 801, e i punti con Nt > 3201 non
    % entrerebbero nella frontiera. Servono solo a far durare di piu' il run.
    % Si stampa anche il costo nodi-passo NS * (Nt - 1), indipendente dalla
    % macchina.
    %
    % Stampa, per alcune tolleranze, la griglia piu' economica di ogni schema,
    % per tempo e per nodi-passo; salva fig/exp04_efficienza.png.

    par = parametri();
    E = par.E;
    Smax = 4 * E;
    nomi = {'implicito', 'Crank-Nicolson', 'CN + Rannacher'};
    schemi = struct('nome', nomi, 'theta', {1, 0.5, 0.5}, 'nRann', {0, 0, 2});
    NtMax = [25601, 3201, 3201];  % Nt massimo per schema
    ns = numel(schemi);

    NSV = [101, 201, 401, 801, 1601, 3201];
    NtV = [26, 51, 101, 201, 401, 801, 1601, 3201, 6401, 12801, 25601];
    nRip = 3;  % ripetizioni della misura di tempo...
    tRip = 0.5;  % ...solo per i run che durano meno di tRip secondi
    [gNS, gNt] = ndgrid(NSV, NtV);
    gNS = gNS(:);
    gNt = gNt(:);
    np = numel(gNS);

    tempo = zeros(np, ns);
    eV = zeros(np, ns);
    eG = zeros(np, ns);
    for s = 1:ns
        sc = schemi(s);
        for p = 1:np
            if gNt(p) > NtMax(s)
                tempo(p, s) = NaN;  % griglia non provata
                continue;
            end
            t = inf;
            k = 0;
            while k == 0 || (k < nRip && t < tRip)  % i run lunghi non si ripetono
                tic;
                [Sv, U] = risolvi_theta('call', par, gNS(p), gNt(p), Smax, sc.theta, sc.nRann);
                t = min(t, toc);
                k = k + 1;
            end
            tempo(p, s) = t;
            [~, G] = greche_griglia(Sv, U);
            [Ue, ~, Ge] = bs_esatta('call', Sv, par);
            k = Sv >= 0.5 * E & Sv <= 1.5 * E;
            eV(p, s) = max(abs(U(k) - Ue(k)));
            eG(p, s) = max(abs(G(k) - Ge(k)));
        end
    end
    costo = gNS .* (gNt - 1);

    %% Tabelle: griglia piu' economica per raggiungere una tolleranza
    % scelta per tempo minimo (dipende dalla macchina e varia un po' fra un
    % run e l'altro) e per costo minimo in nodi-passo (riproducibile)
    D.tempo = tempo;
    D.costo = costo;
    D.gNS = gNS;
    D.gNt = gNt;
    D.nomi = nomi;
    tolV = [1e-3, 3e-4, 1e-4, 3e-5];
    stampa_tolleranze('prezzo', tolV, eV, 'tempo', D);
    stampa_tolleranze('prezzo', tolV, eV, 'costo', D);
    tolG = [1e-5, 1e-6, 1e-7];
    stampa_tolleranze('Gamma', tolG, eG, 'tempo', D);
    stampa_tolleranze('Gamma', tolG, eG, 'costo', D);

    %% Figura: frontiere di Pareto
    f = figure('visible', 'off', 'Position', [100, 100, 1100, 420]);
    errori = {eV, eG};
    etichette = {'errore massimo sul prezzo', 'errore massimo sul \Gamma'};
    for q = 1:2
        subplot(1, 2, q);
        for s = 1:ns
            idx = fronte(tempo(:, s), errori{q}(:, s));
            loglog(tempo(idx, s), errori{q}(idx, s), 'o-', 'LineWidth', 1.2);
            hold on;
        end
        grid on;
        xlabel('tempo di calcolo [s]');
        ylabel(etichette{q});
        if q == 1
            legend(nomi, 'Location', 'southwest');
        end
    end
    salva_figura(f, 'exp04_efficienza.png');
end

function idx = fronte(t, e)
    % indici della frontiera di Pareto: ordinati per tempo crescente, si tiene
    % un punto solo se ha errore minore di tutti quelli piu' veloci
    prova = find(~isnan(t));
    [~, ord] = sort(t(prova));
    ord = prova(ord);
    idx = [];
    eMin = inf;
    for j = ord'
        if e(j) < eMin
            idx(end + 1) = j;  % #ok<AGROW>
            eMin = e(j);
        end
    end
end

function stampa_tolleranze(cosa, tolV, err, criterio, D)
    % per ogni tolleranza e schema, fra le griglie con errore <= tol, quella di
    % tempo minimo (criterio = 'tempo') o di costo minimo ('costo'); stampa
    % tempo, griglia (NS, Nt) e costo in nodi-passo, '-' se nessuna griglia
    % provata arriva alla tolleranza
    fprintf('\nErrore sul %s <= tol: griglia di %s minimo\n', cosa, criterio);
    fprintf('%8s', 'tol');
    for s = 1:numel(D.nomi)
        fprintf(' | %-34s', D.nomi{s});
    end
    fprintf('\n');
    for tol = tolV
        fprintf('%8.0e', tol);
        for s = 1:numel(D.nomi)
            ok = find(err(:, s) <= tol & ~isnan(D.tempo(:, s)));
            if isempty(ok)
                fprintf(' | %-34s', '-');
                continue;
            end
            if strcmp(criterio, 'tempo')
                [~, j] = min(D.tempo(ok, s));
            else
                [~, j] = min(D.costo(ok));
            end
            j = ok(j);
            griglia = sprintf('(%d, %d)', D.gNS(j), D.gNt(j));
            fprintf(' | %8.3f s %-13s %9.2e', D.tempo(j, s), griglia, D.costo(j));
        end
        fprintf('\n');
    end
end

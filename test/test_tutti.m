function test_tutti()
    % TEST_TUTTI  Controlli di correttezza del codice in src/.
    %
    % Si lancia dalla radice del progetto (main.m aggiunge i percorsi).
    % Ogni test stampa OK oppure si ferma con un errore.

    par = parametri();

    %% 1. Thomas contro backslash su un sistema tridiagonale a dominanza diagonale
    rand('seed', 1);
    n = 50;
    a = rand(n, 1);
    c = rand(n, 1);
    b = 2 + a + c;
    d = rand(n, 1);
    A = diag(b) + diag(a(2:n), -1) + diag(c(1:n - 1), 1);
    controlla('Thomas = backslash', norm(thomas(a, b, c, d) - A \ d, inf), 1e-12);

    %% 2. Parita' put-call con dividendi
    S = linspace(1, 300, 50)';
    C = bs_esatta('call', S, par);
    P = bs_esatta('put', S, par);
    parita = C - P - (S * exp(-par.q * par.T) - par.E * exp(-par.r * par.T));
    controlla('parita'' put-call', norm(parita, inf), 1e-12);

    %% 3. Greche esatte contro differenze finite sulle formule chiuse
    S = linspace(50, 200, 31)';
    h = 1e-3;
    for tipo = {'call', 'put', 'binaria'}
        t = tipo{1};
        [V, D, G, Th, Ve] = bs_esatta(t, S, par);
        Vp = bs_esatta(t, S + h, par);
        Vm = bs_esatta(t, S - h, par);
        controlla(['Delta ', t], norm(D - (Vp - Vm) / (2 * h), inf), 1e-6);
        controlla(['Gamma ', t], norm(G - (Vp - 2 * V + Vm) / h^2, inf), 1e-4);
        % Theta = dV/dt = -dV/dtau
        Vtp = bs_esatta(t, S, par, par.T + h);
        Vtm = bs_esatta(t, S, par, par.T - h);
        controlla(['Theta ', t], norm(Th + (Vtp - Vtm) / (2 * h), inf), 1e-6);
        hs = 1e-4;  % passo piu' piccolo: la Vega ha derivata terza grande in sig
        ps = par;
        ps.sig = par.sig + hs;
        Vsp = bs_esatta(t, S, ps);
        ps.sig = par.sig - hs;
        Vsm = bs_esatta(t, S, ps);
        controlla(['Vega ', t], norm(Ve - (Vsp - Vsm) / (2 * hs), inf), 1e-5);
    end

    %% 4. Con theta = 1 si ritrova risolvifdthomas.m del laboratorio
    % Valori ottenuti eseguendo il codice del laboratorio (dati.m, Smax = 4E):
    % NS = 101, Nt = 101: errore 4.191808015298371e-02, u(26) = 1.240072831541306e+01
    % NS = 201, Nt = 401: errore 1.044747759139852e-02, u(51) = 1.243219891797465e+01
    casi = [
        101, 101, 4.191808015298371e-02, 1.240072831541306e+01, 26
        201, 401, 1.044747759139852e-02, 1.243219891797465e+01, 51
    ];
    for j = 1:size(casi, 1)
        [Sv, U] = risolvi_theta('call', par, casi(j, 1), casi(j, 2), 4 * par.E, 1);
        eMax = errore_griglia(Sv, U, bs_esatta('call', Sv, par), par.S0);
        nome = sprintf('implicito = laboratorio (NS=%d, Nt=%d)', casi(j, 1), casi(j, 2));
        controlla([nome, ', errore'], abs(eMax - casi(j, 3)), 1e-12);
        controlla([nome, ', S0'], abs(U(casi(j, 5)) - casi(j, 4)), 1e-12);
    end

    %% 5. Le due vie di soluzione (thomas.m e backslash sparso) coincidono
    for th = [1, 0.5]
        [~, Ut] = risolvi_theta('call', par, 201, 101, 4 * par.E, th, 2, 'thomas');
        [~, Ub] = risolvi_theta('call', par, 201, 101, 4 * par.E, th, 2, 'backslash');
        nome = sprintf('thomas = backslash nel solutore (theta = %g)', th);
        controlla(nome, norm(Ut - Ub, inf), 1e-10);
    end

    %% 6. Crank-Nicolson + Rannacher batte l'implicito a parita' di griglia
    % Con NS = 2001, Nt = 51 l'errore dell'implicito e' circa 3.4e-2, quello di
    % CN + Rannacher circa 5.9e-4 (vedi exp01): si chiede almeno un fattore 10.
    Sv = (0:2000)' * (4 * par.E / 2000);
    Ues = bs_esatta('call', Sv, par);
    [~, U1] = risolvi_theta('call', par, 2001, 51, 4 * par.E, 1);
    [~, U2] = risolvi_theta('call', par, 2001, 51, 4 * par.E, 0.5, 2);
    [~, e1] = errore_griglia(Sv, U1, Ues, par.S0);
    [~, e2] = errore_griglia(Sv, U2, Ues, par.S0);
    controlla('CN + Rannacher: errore in S0 < 1e-3', e2, 1e-3);
    controlla('CN + Rannacher: errore < errore implicito / 10', e2 / (e1 / 10), 1);

    fprintf('Tutti i test superati.\n');
end

function controlla(nome, valore, tol)
    if ~(valore <= tol)
        error('FALLITO: %s (%.3e > %.1e)', nome, valore, tol);
    end
    fprintf('OK   %-50s %.2e\n', nome, valore);
end

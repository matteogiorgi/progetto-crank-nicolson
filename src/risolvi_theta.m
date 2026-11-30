function [Svet, U] = risolvi_theta(tipo, par, NS, Nt, Smax, theta, nRann, risolutore)
    % RISOLVI_THETA  Black-Scholes con differenze finite e theta-schema in tempo.
    %
    % [Svet, U] = risolvi_theta(tipo, par, NS, Nt, Smax, theta, nRann, risolutore)
    %
    % tipo:  'call', 'put' o 'binaria' (vedi bs_esatta.m)
    % par:   parametri (vedi parametri.m). Campo facoltativo par.binNodo:
    % valore del payoff della binaria nel nodo S = E (default 1/2, la
    % media del payoff sulla cella; vedi payoff)
    % NS:    numero di nodi in S (griglia uniforme su [0, Smax])
    % Nt:    numero di nodi in tau (i passi temporali sono Nt - 1)
    % Smax:  estremo destro del dominio troncato
    % theta: 0 = esplicito, 1 = implicito (laboratorio), 1/2 = Crank-Nicolson
    % nRann: numero di passi iniziali sostituiti, ciascuno, da due mezzi
    % passi impliciti (smoothing di Rannacher); default 0
    % risolutore: 'backslash' (default) o 'thomas'. Con 'backslash' il sistema
    % tridiagonale sparso e' risolto da LAPACK (stessa eliminazione
    % di Thomas, ma in codice compilato: in Octave e' molto piu'
    % veloce del ciclo for di thomas.m). I due danno lo stesso
    % risultato (vedi test_tutti.m).
    %
    % Svet:  vettore colonna dei nodi in S
    % U:     prezzo approssimato a tau = par.T (cioe' oggi) nei nodi Svet
    %
    % Con tau = T - t l'equazione e'
    % dU/dtau = L U,  L U = 1/2 sig^2 S^2 U_SS + (r - q) S U_S - r U,
    % e il theta-schema e'
    % (I - theta dt L) U^{k+1} = (I + (1 - theta) dt L) U^k.
    % Con theta = 1 si ritrovano esattamente i coefficienti ax, bx, cx di
    % risolvifdthomas.m.

    if nargin < 7 || isempty(nRann)
        nRann = 0;
    end
    if nargin < 8 || isempty(risolutore)
        risolutore = 'backslash';
    end

    sig = par.sig;
    r = par.r;
    g = par.r - par.q;

    dS = Smax / (NS - 1);
    Svet = (0:NS - 1)' * dS;
    dt = par.T / (Nt - 1);

    % coefficienti dell'operatore L: (L U)_i = al_i U_{i-1} + be_i U_i + ga_i U_{i+1}
    al = 0.5 * sig^2 * Svet.^2 / dS^2 - 0.5 * g * Svet / dS;
    be = -sig^2 * Svet.^2 / dS^2 - r;
    ga = 0.5 * sig^2 * Svet.^2 / dS^2 + 0.5 * g * Svet / dS;
    % nelle righe di bordo L e' nulla: li' valgono le condizioni di Dirichlet
    al([1, NS]) = 0;
    be([1, NS]) = 0;
    ga([1, NS]) = 0;

    % dati della griglia passati alle sottofunzioni
    G.al = al;
    G.be = be;
    G.ga = ga;
    G.NS = NS;
    G.tipo = tipo;
    G.Smax = Smax;
    G.par = par;
    G.risolutore = risolutore;

    % matrici del passo theta (ampiezza dt) e del mezzo passo implicito (Rannacher)
    passoTheta = prepara(G, theta, dt);
    if nRann > 0
        passoImpl = prepara(G, 1, dt / 2);
    end

    binNodo = 0.5;
    if isfield(par, 'binNodo')
        binNodo = par.binNodo;
    end
    U = payoff(tipo, Svet, par.E, binNodo);
    for k = 1:Nt - 1
        tau0 = (k - 1) * dt;
        if k <= nRann
            U = esegui(G, passoImpl, U, tau0 + dt / 2);
            U = esegui(G, passoImpl, U, tau0 + dt);
        else
            U = esegui(G, passoTheta, U, tau0 + dt);
        end
    end
end

function P = prepara(G, th, h)
    % matrici del theta-schema con passo h:
    % A = I - th h L (sinistra), B = I + (1 - th) h L (destra)
    NS = G.NS;
    P.th = th;
    P.a = -th * h * G.al;  % diagonale inferiore (conta da 2 a NS)
    P.b = 1 - th * h * G.be;  % diagonale principale
    P.c = -th * h * G.ga;  % diagonale superiore (conta da 1 a NS-1)
    % spdiags vuole le diagonali come colonne lunghe NS: la inferiore
    % allineata in alto, la superiore allineata in basso
    colA = [vertcat(P.a(2:end), 0), P.b, vertcat(0, P.c(1:end - 1))];
    colL = [vertcat(G.al(2:end), 0), G.be, vertcat(0, G.ga(1:end - 1))];
    P.A = spdiags(colA, -1:1, NS, NS);
    P.B = speye(NS) + (1 - th) * h * spdiags(colL, -1:1, NS, NS);
end

function Unew = esegui(G, P, Uold, tauNew)
    % un passo del theta-schema, da tauNew - h a tauNew
    d = P.B * Uold;
    [d(1), d(G.NS)] = bordo(G.tipo, G.Smax, tauNew, G.par);
    if P.th == 0
        Unew = d;  % esplicito: nessun sistema da risolvere
    elseif strcmp(G.risolutore, 'thomas')
        Unew = thomas(P.a, P.b, P.c, d);
    else
        Unew = P.A \ d;
    end
end

function V = payoff(tipo, S, E, binNodo)
    % payoff a scadenza nei nodi S. La binaria e' discontinua in S = E, che e'
    % un nodo: li' si usa binNodo. Con 1/2 (media del payoff sulla cella
    % [E - dS/2, E + dS/2]) l'errore in S resta di ordine 2; con 0 o 1 scende
    % all'ordine 1 (vedi exp03_binaria.m).
    switch tipo
        case 'call'
            V = max(S - E, 0);
        case 'put'
            V = max(E - S, 0);
        case 'binaria'
            V = double(S > E);
            V(abs(S - E) < 1e-12 * E) = binNodo;
        otherwise
            error('risolvi_theta: tipo "%s" non riconosciuto', tipo);
    end
end

function [v0, vmax] = bordo(tipo, Smax, tau, par)
    % condizioni al contorno in S = 0 e S = Smax
    E = par.E;
    r = par.r;
    q = par.q;
    switch tipo
        case 'call'
            v0 = 0;
            vmax = Smax * exp(-q * tau) - E * exp(-r * tau);
        case 'put'
            v0 = E * exp(-r * tau);
            vmax = 0;
        case 'binaria'
            v0 = 0;
            vmax = exp(-r * tau);
    end
end

function [V, Delta, Gamma, Theta, Vega] = bs_esatta(tipo, S, par, tau)
    % BS_ESATTA  Prezzo e greche esatte nel modello di Black-Scholes.
    %
    % [V, Delta, Gamma, Theta, Vega] = bs_esatta(tipo, S, par, tau)
    %
    % tipo: 'call', 'put' oppure 'binaria' (cash-or-nothing call: paga 1 se
    % S(T) > E, 0 altrimenti)
    % S:    vettore dei prezzi del sottostante (anche S = 0)
    % par:  struttura dei parametri (vedi parametri.m)
    % tau:  tempo alla scadenza, tau > 0 (se omesso, tau = par.T)
    %
    % Theta e' la derivata rispetto al tempo di calendario t (non rispetto a
    % tau): Theta = dV/dt = -dV/dtau.
    %
    % La funzione di ripartizione normale e' scritta con erfc, cosi' il codice
    % gira anche su Octave senza il pacchetto statistics.

    if nargin < 4
        tau = par.T;
    end

    E = par.E;
    sig = par.sig;
    r = par.r;
    q = par.q;
    S = S(:);

    Ncdf = @(x) 0.5 * erfc(-x / sqrt(2));
    npdf = @(x) exp(-0.5 * x.^2) / sqrt(2 * pi);

    V = zeros(size(S));
    Delta = V;
    Gamma = V;
    Theta = V;
    Vega = V;

    % nodi con S > 0: formule chiuse
    p = S > 0;
    Sp = S(p);
    st = sig * sqrt(tau);
    d1 = (log(Sp / E) + (r - q + 0.5 * sig^2) * tau) / st;
    d2 = d1 - st;
    eq = exp(-q * tau);
    er = exp(-r * tau);
    % termine comune a Theta di call e put
    thetaVol = -Sp .* eq .* npdf(d1) * sig / (2 * sqrt(tau));

    switch tipo
        case 'call'
            V(p) = Sp .* eq .* Ncdf(d1) - E * er * Ncdf(d2);
            Delta(p) = eq * Ncdf(d1);
            Gamma(p) = eq * npdf(d1) ./ (Sp * st);
            Theta(p) = thetaVol + q * Sp .* eq .* Ncdf(d1) - r * E * er * Ncdf(d2);
            Vega(p) = Sp .* eq .* npdf(d1) * sqrt(tau);
        case 'put'
            V(p) = E * er * Ncdf(-d2) - Sp .* eq .* Ncdf(-d1);
            Delta(p) = eq * (Ncdf(d1) - 1);
            Gamma(p) = eq * npdf(d1) ./ (Sp * st);
            Theta(p) = thetaVol - q * Sp .* eq .* Ncdf(-d1) + r * E * er * Ncdf(-d2);
            Vega(p) = Sp .* eq .* npdf(d1) * sqrt(tau);
        case 'binaria'
            V(p) = er * Ncdf(d2);
            Delta(p) = er * npdf(d2) ./ (Sp * st);
            Gamma(p) = -er * npdf(d2) .* d1 ./ (Sp.^2 * st^2);
            Theta(p) = r * er * Ncdf(d2) + er * npdf(d2) .* (d1 / (2 * tau) - (r - q) / st);
            Vega(p) = -er * npdf(d2) .* d1 / sig;
        otherwise
            error('bs_esatta: tipo "%s" non riconosciuto', tipo);
    end

    % nodo S = 0: limiti delle formule
    z = ~p;
    if any(z)
        switch tipo
            case 'call'
                V(z) = 0;
                Delta(z) = 0;
            case 'put'
                V(z) = E * er;
                Delta(z) = -eq;
                Theta(z) = r * E * er;
            case 'binaria'
                V(z) = 0;
                Delta(z) = 0;
        end
    end
end

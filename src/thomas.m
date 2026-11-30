function x = thomas(a, b, c, d)
    % THOMAS  Risolve un sistema lineare tridiagonale con l'algoritmo di Thomas.
    %
    % x = thomas(a, b, c, d)
    %
    % a: diagonale inferiore (conta da a(2) ad a(n); a(1) e' ignorato)
    % b: diagonale principale
    % c: diagonale superiore (conta da c(1) a c(n-1); c(n) e' ignorato)
    % d: termini noti
    %
    % Stessa convenzione di thomas.m del laboratorio. Costo O(n). Non fa
    % pivoting: e' sicuro se la matrice e' a dominanza diagonale, come quelle
    % del theta-schema con theta > 0 (vedi relazione).

    n = numel(d);
    x = zeros(n, 1);
    cp = zeros(n, 1);
    dp = zeros(n, 1);

    % eliminazione in avanti
    cp(1) = c(1) / b(1);
    dp(1) = d(1) / b(1);
    for i = 2:n
        den = b(i) - a(i) * cp(i - 1);
        cp(i) = c(i) / den;
        dp(i) = (d(i) - a(i) * dp(i - 1)) / den;
    end

    % sostituzione all'indietro
    x(n) = dp(n);
    for i = n - 1:-1:1
        x(i) = dp(i) - cp(i) * x(i + 1);
    end
end

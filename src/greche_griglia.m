function [Delta, Gamma] = greche_griglia(Svet, U)
    % GRECHE_GRIGLIA  Delta e Gamma dalla soluzione su griglia uniforme.
    %
    % [Delta, Gamma] = greche_griglia(Svet, U)
    %
    % Differenze centrate nei nodi interni (le stesse della PDE):
    % Delta_i = (U_{i+1} - U_{i-1}) / (2 dS)
    % Gamma_i = (U_{i+1} - 2 U_i + U_{i-1}) / dS^2
    % Nei due nodi di bordo il valore e' NaN.

    dS = Svet(2) - Svet(1);
    n = numel(U);
    Delta = nan(n, 1);
    Gamma = nan(n, 1);
    i = 2:n - 1;
    Delta(i) = (U(i + 1) - U(i - 1)) / (2 * dS);
    Gamma(i) = (U(i + 1) - 2 * U(i) + U(i - 1)) / dS^2;
end

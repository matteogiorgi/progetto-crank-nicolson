function [eMax, eS0] = errore_griglia(Svet, Unum, Uesatta, S0)
    % ERRORE_GRIGLIA  Errore massimo sulla griglia e errore nel punto S0.
    %
    % [eMax, eS0] = errore_griglia(Svet, Unum, Uesatta, S0)
    %
    % eMax: max_i |Unum_i - Uesatta_i| sui nodi dove Uesatta e' definita
    % (e' la misura di errore di risolvifdthomas.m del laboratorio)
    % eS0:  |Unum - Uesatta| nel nodo S0 (S0 deve essere un nodo)

    ok = ~isnan(Unum) & ~isnan(Uesatta);
    eMax = max(abs(Unum(ok) - Uesatta(ok)));

    [dist, i0] = min(abs(Svet - S0));
    if dist > 1e-10 * max(1, abs(S0))
        error('errore_griglia: S0 = %g non e'' un nodo della griglia', S0);
    end
    eS0 = abs(Unum(i0) - Uesatta(i0));
end

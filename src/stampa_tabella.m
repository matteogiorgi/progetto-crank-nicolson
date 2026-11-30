function stampa_tabella(titolo, nomeN, Nv, err, nomi)
    % STAMPA_TABELLA  Tabella di errori e rapporti tra errori successivi.
    %
    % stampa_tabella(titolo, nomeN, Nv, err, nomi)
    %
    % titolo: titolo della tabella
    % nomeN:  intestazione della prima colonna (es. 'Nt')
    % Nv:     valori della prima colonna, uno per riga
    % err:    matrice degli errori, una riga per valore di Nv e una colonna
    % per schema
    % nomi:   cell array con il nome di ogni schema
    %
    % Il rapporto err(j-1)/err(j) stima l'ordine: ~2 per l'ordine 1 e ~4 per
    % l'ordine 2 quando il passo si dimezza.

    fprintf('\n%s\n', titolo);
    fprintf('%6s', nomeN);
    for s = 1:numel(nomi)
        fprintf(' | %-24s', nomi{s});
    end
    fprintf('\n%6s', '');
    for s = 1:numel(nomi)
        fprintf(' | %11s %12s', 'errore', 'rapporto');
    end
    fprintf('\n');
    for j = 1:numel(Nv)
        fprintf('%6d', Nv(j));
        for s = 1:numel(nomi)
            if j == 1
                fprintf(' | %11.3e %12s', err(j, s), '');
            else
                fprintf(' | %11.3e %12.2f', err(j, s), err(j - 1, s) / err(j, s));
            end
        end
        fprintf('\n');
    end
end

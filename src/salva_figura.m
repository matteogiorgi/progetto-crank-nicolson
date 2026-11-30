function salva_figura(f, nome)
    % SALVA_FIGURA  Salva la figura f in fig/<nome> (PNG, 150 dpi) e la chiude.
    %
    % salva_figura(f, nome)

    cartella = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'fig');
    print(f, fullfile(cartella, nome), '-dpng', '-r150');
    close(f);
end

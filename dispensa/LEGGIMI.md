# Dispensa del progetto Crank-Nicolson

Spiega come funziona il progetto: teoria (θ-schema, stabilità,
smoothing di Rannacher, greche sulla griglia) e, per ogni argomento,
dove si trova nel codice e cosa mostrano gli esperimenti. È per
studio personale, non da consegnare: la relazione è in `../relazione/`.

- `dispensa.tex`: file principale (preambolo e struttura), stile della
  dispensa di Matematica finanziaria (`materiale_matefin/dispensa`).
- `capitoli/`: un file per capitolo, più frontespizio, premessa e
  appendici (formulario, soluzioni).
- `dispensa.pdf`: il risultato compilato (A4).

Non ha figure né tabelle proprie: usa quelle del progetto.

- Figure: `../fig/*.png`, prodotte da `main.m`.
- Tabelle: `../relazione/tabelle/*.tex`, generate da
  `../relazione/genera_tabelle.py` dall'output di `main.m`.

I segnalini nel margine ("MF 4.8, p. 76") rimandano alla dispensa di
Matematica finanziaria, `../../materiale_matefin/dispensa/dispensa.pdf`
(versione del 2026-11-19); sono solo testo, senza collegamento. Se
quella dispensa viene ricompilata con pagine diverse, i numeri vanno
ricontrollati; la macro è `\mf[argomento]{sezione}{pagina}` in `dispensa.tex`.

Per aggiornare tutto dopo una modifica al codice:

```text
>> main                                   % in MATLAB, dalla radice
$ cd relazione && python3 genera_tabelle.py output-main.txt tabelle
$ cd ../dispensa && make
```

I numeri citati a mano nel testo (non nelle tabelle) vengono
dall'esecuzione con MATLAB del 2026-12-13: se il codice cambia vanno
ricontrollati sull'output. I tempi di calcolo cambiano a ogni
esecuzione.

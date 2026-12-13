# Crank-Nicolson e greche per Black-Scholes

Progetto per l'esame di Matematica finanziaria (prof. L. V. Ballestra).

Approfondimento sulle differenze finite per l'equazione di
Black-Scholes viste a lezione. Il laboratorio usa lo schema implicito
(Eulero all'indietro in tempo, `risolvifdthomas.m`), che converge con
ordine 1 in $\Delta t$. Qui lo si generalizza al θ-schema, che contiene
esplicito (θ = 0), implicito (θ = 1) e Crank-Nicolson (θ = 1/2), e si
confrontano i metodi per:

- ordine di convergenza in $\Delta t$ e in $\Delta S$;
- efficienza: errore a parità di tempo di calcolo;
- qualità delle greche (Delta, Gamma) calcolate sulla griglia;
- comportamento con payoff non lisci (call, opzione binaria) e
  smoothing di Rannacher.

Il riferimento esatto è sempre la formula di Black-Scholes, con le
greche in forma chiusa.

## Struttura

```text
main.m            punto di ingresso: test, poi esperimenti
motivazione.md    perché questo progetto: traccia per il colloquio
src/              funzioni (una per file)
  parametri.m       dati del problema test (gli stessi di dati.m)
  bs_esatta.m       prezzo e greche esatte: call, put, binaria
  risolvi_theta.m   solutore θ-schema, con smoothing di Rannacher
  thomas.m          algoritmo di Thomas per sistemi tridiagonali
  stampa_tabella.m  tabella di errori e rapporti
  salva_figura.m    salva una figura in fig/
  greche_griglia.m  Delta e Gamma dalla soluzione su griglia
  errore_griglia.m  errore massimo sulla griglia e in S0
exp/              uno script per esperimento, salva le figure in fig/
test/test_tutti.m controlli di correttezza
fig/              figure generate (non versionate)
relazione/        relazione in LaTeX: versione estesa di lavoro e
                  versione finale di 6 pagine (flag \ifestesa)
  main.tex          preambolo, budget di pagine per sezione
  finale.tex        include main.tex in versione finale
  latexmkrc         configurazione di latexmk (compila entrambe)
  sezioni/          una sezione per file
  tabelle/          tabelle generate da genera_tabelle.py
  genera_tabelle.py output di main.m -> tabelle LaTeX
  output-main.txt   output di main.m da cui sono generate le tabelle
  bibliografia.bib
```

La relazione si compila con `latexmk` dalla cartella `relazione/`
(pdflatex + biber; file intermedi in `build/`). Un solo comando produce
le due versioni:

- `relazione/relazione.pdf`: versione estesa, di lavoro (`main.tex`);
- `relazione/finale.pdf`: versione finale, al massimo 6 pagine
  (`finale.tex`, che include `main.tex` spegnendo il materiale fra
  `\ifestesa` e `\fi`).

Le figure vengono da `fig/`: prima va eseguito `main.m`.

## Come si esegue

Dalla radice del progetto:

```text
MATLAB:  >> main
Octave:  $ octave --no-gui main.m
```

L'esecuzione completa dura, con Octave, circa quattro minuti e mezzo:
quasi tutto per `exp01_convergenza` (convergenza in tempo con
`NS = 100001`), `exp04_efficienza` (molte griglie, tempi misurati più
volte) e `exp06_esplicito` (run espliciti fino a 56 000 passi).

`main.m` salva anche tutto l'output in `relazione/output-main.txt` (con
`diary`, riscrivendo il file a ogni esecuzione), sia da MATLAB sia da
Octave. Per aggiornare le tabelle della relazione lo si passa a
`genera_tabelle.py`, poi si compila:

```text
$ cd relazione
$ python3 genera_tabelle.py output-main.txt tabelle
$ latexmk
```

Lo script si rifiuta di generare le tabelle se l'output non contiene
"Tutti i test superati.". I tempi di calcolo (tabelle di exp04 ed exp06)
cambiano a ogni esecuzione: rigenerandole, vanno ricontrollati i tempi
citati nel testo.

Funziona con MATLAB e con Octave (provato con Octave 8.4), senza
toolbox: la normale è scritta con `erfc`.

## Come funziona

### Struttura: chi chiama chi

`main.m` lancia prima i test: se un controllo fallisce, `test_tutti`
si ferma con un errore e gli esperimenti non partono. Tutto il calcolo
passa da due funzioni: `risolvi_theta` (la soluzione numerica) e
`bs_esatta` (il riferimento esatto).

```mermaid
flowchart TD
    main["main.m"] --> test["test_tutti<br/>22 controlli"]
    test -- "tutti superati" --> exp["exp01 ... exp06<br/>un esperimento per file"]

    test --> solver
    exp --> solver
    test --> esatta
    exp --> esatta

    subgraph src["src/"]
        solver["risolvi_theta<br/>theta-schema + Rannacher"] --> thomas["thomas<br/>(opzione, confrontata nei test)"]
        esatta["bs_esatta<br/>prezzo e greche esatti"]
        par["parametri"]
        greche["greche_griglia"]
        err["errore_griglia"]
        tab["stampa_tabella"]
        fig["salva_figura"]
    end

    exp --> par & greche & err & tab & fig
    test --> par & err
    tab --> out[/"output a schermo"/]
    fig --> png[/"fig/*.png"/]
```

Quali funzioni di supporto usa ogni esperimento:

| | `greche_griglia` | `errore_griglia` | `stampa_tabella` | `salva_figura` |
|---|:-:|:-:|:-:|:-:|
| exp01 convergenza | | x | x | x |
| exp02 greche | x | | x | x |
| exp03 binaria | x | x | x | x |
| exp04 efficienza | x | | | x |
| exp05 rannacher | x | x | x | x |
| exp06 esplicito | | x | | x |

Tutti usano `parametri`, `risolvi_theta` e `bs_esatta`. exp04, exp05 ed
exp06 stampano parte delle tabelle direttamente con `fprintf`.

### Flusso dei dati: dai parametri alla relazione

```mermaid
flowchart TD
    par["parametri<br/>S0, E, sigma, r, q, T"] --> solver
    scelta["scelta dell'esperimento<br/>tipo, NS, Nt, Smax = 4E, theta, nR"] --> solver
    solver["risolvi_theta"] --> U["prezzo U sui nodi"]
    U --> greche["greche_griglia<br/>Delta, Gamma con differenze centrate"]
    par --> esatta["bs_esatta<br/>V, Delta, Gamma esatti"]
    U --> confronto
    greche --> confronto
    esatta --> confronto["errori<br/>massimo su [E/2, 3E/2], in S0"]
    confronto --> stampa["stampa_tabella / fprintf"]
    confronto --> figura["salva_figura"]
    stampa --> txt[/"relazione/output-main.txt"/]
    txt --> gen["genera_tabelle.py"]
    gen --> tex[/"relazione/tabelle/*.tex"/]
    figura --> png[/"fig/*.png"/]
    tex --> rel["relazione/main.tex<br/>input e includegraphics"]
    png --> rel
    rel --> pdf[/"relazione.pdf"/]
```

I numeri scritti a mano nel testo della relazione (non nelle tabelle)
vanno ricontrollati sull'output ogni volta che il codice cambia.

### Dentro `risolvi_theta`: un solo codice per tutti gli schemi

Esplicito, implicito, Crank-Nicolson e Crank-Nicolson con Rannacher
sono lo stesso ciclo: cambiano solo $\theta$ e la matrice usata nei
primi $n_R$ passi. Con $\tau = T - t$ si parte dal payoff ($\tau = 0$)
e si avanza fino a $\tau = T$, cioè a oggi.

```mermaid
flowchart TD
    in["tipo, par, NS, Nt, Smax, theta, nRann"] --> griglia["griglia uniforme<br/>dS = Smax/(NS-1), dt = T/(Nt-1)"]
    griglia --> L["operatore L tridiagonale<br/>(nullo nelle righe di bordo)"]
    L --> mat["matrici costruite una volta sola<br/>passo theta: A = I - theta dt L, B = I + (1-theta) dt L<br/>se nRann > 0: mezzo passo implicito con dt/2"]
    in --> payoff["payoff a tau = 0<br/>binaria: 1/2 nel nodo S = E"]
    payoff --> ciclo{"k = 1 ... Nt-1<br/>k <= nRann ?"}
    mat --> ciclo
    ciclo -- "si'" --> mezzi["due mezzi passi impliciti<br/>(smoothing di Rannacher)"]
    ciclo -- "no" --> passo["un passo theta"]
    mezzi --> uno
    passo --> uno
    subgraph uno["ogni passo (o mezzo passo)"]
        d["d = B U"] --> bordo["valori al bordo in d(1), d(NS)<br/>al nuovo istante tau"]
        bordo --> solve{"theta = 0 ?"}
        solve -- "si' (esplicito)" --> esp["U = d"]
        solve -- "no" --> sist["risolvi A U = d<br/>backslash su matrice sparsa (default)<br/>oppure thomas"]
    end
    esp --> fine["U a tau = T: prezzo oggi sui nodi"]
    sist --> fine
```

| Schema | `theta` | `nRann` |
|---|:-:|:-:|
| esplicito | 0 | 0 |
| implicito (laboratorio) | 1 | 0 |
| Crank-Nicolson | 1/2 | 0 |
| Crank-Nicolson + Rannacher | 1/2 | 2 |

## Formattazione

Il codice è formattato con `octfmt` (impostazioni di default). Prima di
ogni commit:

```text
octfmt -w $(find . -name '*.m')
octfmt -l $(find . -name '*.m')   # non deve stampare nulla
```

Righe sotto i 100 caratteri: octfmt unisce le righe spezzate con `...`,
quindi le espressioni lunghe si spezzano con variabili intermedie.

## Scelte

- **Stesse convenzioni del laboratorio**: variabile $\tau = T - t$,
  griglia uniforme su $[0, S_{max}]$ con $S_{max} = 4E$, strike su un
  nodo, condizioni di Dirichlet ai bordi. Con θ = 1, `risolvi_theta.m`
  riproduce `risolvifdthomas.m` fino all'errore di macchina (test 4).
- **Sistema tridiagonale**: per default si risolve con `\` su una
  matrice sparsa (LAPACK, codice compilato). È la stessa eliminazione di
  Thomas, ma in Octave il ciclo `for` di `thomas.m` è molto più lento,
  e falserebbe i confronti sui tempi di calcolo. `thomas.m` resta
  disponibile come opzione e dà lo stesso risultato (test 5).
- **Rannacher**: i primi `nRann` passi di Crank-Nicolson sono
  sostituiti ciascuno da due mezzi passi impliciti, così la griglia
  temporale non cambia.
- **Payoff della binaria nello strike**: vale 1/2, la media del payoff
  sulla cella intorno a $E$. Con 0 (cioè `S > E`) l'errore in $S$
  scende all'ordine 1 per tutti gli schemi (exp03, parte 3). Si cambia
  con il campo facoltativo `par.binNodo`.

## Stato

- [x] Solutore θ, formule esatte, test
- [x] `exp01_convergenza`: ordini in $\Delta t$ e $\Delta S$
- [x] `exp02_greche`: Delta e Gamma sulla griglia, oscillazioni di CN
- [x] `exp03_binaria`: payoff discontinuo, CN contro CN + Rannacher
- [x] `exp04_efficienza`: errore contro tempo di calcolo
- [x] `exp05_rannacher`: quanti passi di Rannacher (scelta di `nRann = 2`)
- [x] `exp06_esplicito`: condizione di stabilità dello schema esplicito
- [ ] (facoltativo) estrapolazione di Richardson sull'implicito
- [ ] relazione

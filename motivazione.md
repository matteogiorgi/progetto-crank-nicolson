# Motivazione del progetto

Traccia per presentare il progetto al prof. Ballestra: perché questo
argomento, cosa aggiunge al corso, perché non è banale. Serve per il
colloquio e come base per l'introduzione della relazione.

## In una frase

Il corso prezza le opzioni con lo schema implicito alle differenze
finite. Il progetto chiede se si può fare meglio con Crank-Nicolson,
quanto meglio, e a quale prezzo, soprattutto sulle greche.

## Versione breve (da dire a voce, circa un minuto)

> Nel laboratorio abbiamo risolto Black-Scholes con lo schema implicito,
> che è stabile ma ha ordine 1 in tempo. Lo si vede in
> `convergenzafd.m`: per isolare l'errore in spazio servono 100 000
> passi temporali, e per mantenere l'accuratezza a ogni raddoppio di
> $N_S$ bisogna quadruplicare $N_t$. Le slide stesse osservano che
> ridurre $\Delta t$ rende il calcolo più lento.
>
> Crank-Nicolson è la risposta standard: stesso costo per passo, ordine
> 2 in tempo. Però il payoff ha un angolo nello strike, che nel corso
> abbiamo già incontrato perché lo strike va messo su un nodo. Con quel
> payoff Crank-Nicolson può oscillare, e le oscillazioni si vedono
> soprattutto sul Gamma, cioè proprio sulla greca che serve per la
> copertura.
>
> Ho quindi implementato il θ-schema, che contiene esplicito, implicito
> e Crank-Nicolson. Li confronto su ordine di convergenza, efficienza,
> greche e payoff discontinui, e aggiungo lo smoothing di Rannacher, che
> elimina le oscillazioni. Il riferimento è sempre la formula esatta di
> Black-Scholes.

## Gli argomenti

### 1. Nasce dagli approfondimenti della dispensa

Crank-Nicolson e le greche sono due approfondimenti che avevo aggiunto
alla mia dispensa del corso, e che a lezione non sono stati trattati.
Il progetto li tiene insieme. I due temi non sono indipendenti: il
difetto di Crank-Nicolson si vede soprattutto sulle greche.

### 2. Approfondisce il corso senza ripeterlo

Nel corso ci sono:

- gli schemi esplicito e implicito per Black-Scholes (slide 04), con
  l'osservazione che l'esplicito è soggetto a instabilità;
- il codice di laboratorio con l'implicito e l'algoritmo di Thomas
  (`risolvifdthomas.m`) e lo studio della convergenza
  (`convergenzafd.m`);
- la raccomandazione pratica di mettere lo strike su un nodo, perché il
  payoff non è derivabile in $S = E$;
- il Delta come rapporto di copertura (modello binomiale e derivazione
  dell'equazione di Black-Scholes).

Nel corso non ci sono:

- Crank-Nicolson e il θ-schema;
- il calcolo delle greche dalla griglia e il Gamma;
- le oscillazioni di Crank-Nicolson con payoff non lisci e lo smoothing
  di Rannacher;
- il confronto di efficienza fra schemi (errore a parità di tempo di
  calcolo).

Il progetto parte dal codice del laboratorio e ne riproduce i risultati
fino all'errore di macchina: con θ = 1 il solutore nuovo coincide con
`risolvifdthomas.m`. Tutto quello che segue è quindi un'estensione di
ciò che si è fatto a lezione, misurata con gli stessi strumenti.

### 3. Risponde a domande che il corso lascia aperte

Le slide e il laboratorio pongono tre problemi pratici senza
risolverli fino in fondo:

- ridurre $\Delta t$ costa: si può avere più accuratezza senza più
  passi?
- il payoff non è liscio nello strike: che effetto ha oltre al prezzo?
- l'esplicito è instabile: quando, esattamente?

Il progetto risponde a ciascuna con un esperimento numerico. Per
l'esplicito, per esempio, la condizione che si ricava guardando lo
strike sbaglia di un fattore 14-16: l'instabilità nasce vicino a
$S_{\max}$, dove la volatilità in termini assoluti ($\sigma S$) è più
grande, e con $N_S = 101$ servono almeno 807 nodi in tempo, non 58.

### 4. Non è banale: Crank-Nicolson non è "l'implicito ma migliore"

È il punto da far emergere, perché distingue il progetto da un semplice
"ho implementato un altro schema". I risultati già ottenuti lo mostrano.

- **Ordine 2 sì, ma solo con lo smoothing.** Con Rannacher l'errore in
  tempo scende di circa 4 volte a ogni raddoppio di $N_t$. Senza
  Rannacher, con pochi passi temporali, Crank-Nicolson puro fa peggio
  dell'implicito: con $N_t = 26$ l'errore è 0,119 contro 0,068. Poi
  converge in modo irregolare.
- **Il Gamma oscilla.** Con $N_S = 801$ e $N_t = 51$, il Gamma di
  Crank-Nicolson puro ha un picco intorno a 0,2 nello strike, mentre
  il valore esatto non supera 0,0145.
- **Raffinare la griglia peggiora le cose.** A $N_t$ fisso, aumentare
  $N_S$ fa crescere l'errore sul Gamma da $10^{-5}$ a 1,6. La teoria lo
  prevede: il fattore di amplificazione delle alte frequenze tende a 1
  in modulo quando $\Delta t/\Delta S^2$ cresce, e la previsione segue
  l'errore misurato.
- **Il paradosso.** Il vantaggio di Crank-Nicolson è usare pochi passi
  temporali, ma è proprio con pochi passi grandi che fallisce.
  Rannacher risolve il problema in tutti i casi provati, con un costo
  di due passi su cinquanta.
- **Con la binaria il problema arriva al prezzo.** Con $N_S = 3201$ e
  $N_t = 51$, il prezzo di Crank-Nicolson puro sbaglia fino a 0,25 su
  un payoff che vale al massimo 1, e il Delta fino a 2 (il valore esatto
  non supera 0,013). Con Rannacher gli errori sono $2 \cdot 10^{-5}$ e
  $10^{-6}$.
- **Il guadagno è grande.** A parità di errore, e scegliendo per ogni
  schema le griglie più convenienti, Crank-Nicolson + Rannacher costa
  da 30 a 130 volte meno dell'implicito, e il vantaggio cresce con
  l'accuratezza richiesta. Per un errore di $10^{-4}$ sul prezzo
  l'implicito impiega alcuni secondi (fra 6 e 9 nelle esecuzioni fatte)
  e 25 601 passi temporali, Crank-Nicolson + Rannacher qualche
  centesimo di secondo e 201 passi.

Il risultato non è quindi "Crank-Nicolson è più accurato": è un'analisi
di quanto conviene, quando fallisce, perché, e come si rimedia.

### 5. Ha un contenuto finanziario, non solo numerico

Il Gamma misura quanto spesso va ribilanciata la copertura in Delta. Un
Gamma che oscilla nello strike, dove l'opzione è più sensibile, porta a
coperture sbagliate proprio dove contano di più. L'opzione binaria, che
ha un payoff discontinuo, rende il problema visibile già sul prezzo.

## Possibili obiezioni

**"Crank-Nicolson è materiale da manuale."**
Sì, ed è voluto: il progetto è un approfondimento di quanto fatto a
lezione. Il contributo è il confronto sistematico e misurato, con
riferimento esatto, e soprattutto lo studio di quando lo schema
fallisce, ricostruito con esperimenti propri e non solo riportato.

**"Basta cambiare una riga del codice di laboratorio."**
Passare all'implicito a Crank-Nicolson cambia la matrice e il termine
noto. Il resto del lavoro sta altrove: test contro il codice del
laboratorio, greche esatte in forma chiusa, Rannacher, misure di
convergenza separate in tempo e in spazio, analisi del fattore di
amplificazione, confronto dei tempi di calcolo.

**"Perché non un argomento nuovo, ad esempio le barriere o Heston?"**
Sono state considerate. Si è preferito un argomento che approfondisce
il programma invece di aggiungerne un pezzo staccato. Il progetto
lascia aperte estensioni naturali (barriere monitorate in modo
discreto, estrapolazione di Richardson) che si possono discutere.

## Da completare

- [ ] Aggiungere, se vuoi, una frase personale su cosa ti ha
      incuriosito, che solo tu puoi scrivere.

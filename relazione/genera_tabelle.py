#!/usr/bin/env python3
"""Genera le tabelle LaTeX della relazione dall'output testuale di main.m.

Uso, dalla cartella relazione/:

    octave --no-gui --quiet --no-init-file ../main.m > output-main.txt
    python3 genera_tabelle.py output-main.txt tabelle

(il primo comando va lanciato dalla radice del progetto, oppure con il
percorso di main.m). Scrive un file .tex per tabella nella cartella di
destinazione; la relazione li include con \\input{tabelle/...}. La data
nell'intestazione dei file e' quella di modifica del file di output.

Lo script legge le tabelle stampate da stampa_tabella.m e dagli
esperimenti: se cambia il formato della stampa, va aggiornato anche qui.
Solo libreria standard.
"""

import datetime
import os
import sys

# ---------------------------------------------------------------- formati


def sci(x):
    """Numero in notazione scientifica con tre cifre: $2{,}57 \\cdot 10^{-2}$."""
    m, e = f"{float(x):.2e}".split("e")
    return f"${m.replace('.', '{,}')} \\cdot 10^{{{int(e)}}}$"


def dec(x, n, graffe=True):
    """Numero con n decimali e virgola decimale (in LaTeX: {,})."""
    s = f"{float(x):.{n}f}"
    return s.replace(".", "{,}" if graffe else ",")


def tol(s):
    """Tolleranza stampata da exp04 ('1e-03', '3e-04') in LaTeX."""
    m, e = s.split("e")
    if int(m) == 1:
        return f"$10^{{{int(e)}}}$"
    return f"${int(m)} \\cdot 10^{{{int(e)}}}$"


# ---------------------------------------------------------- lettura output


def blocco(righe, titolo):
    """Righe che seguono la riga uguale a titolo, fino alla prima vuota."""
    for i, r in enumerate(righe):
        if r.strip() == titolo:
            fine = i + 1
            while fine < len(righe) and righe[fine].strip():
                fine += 1
            return righe[i + 1 : fine]
    raise ValueError(f"titolo non trovato nell'output: {titolo!r}")


def blocco_dopo(righe, inizio):
    """Righe che seguono la prima riga che inizia con inizio."""
    for i, r in enumerate(righe):
        if r.strip().startswith(inizio):
            fine = i + 1
            while fine < len(righe) and righe[fine].strip():
                fine += 1
            return righe[i + 1 : fine]
    raise ValueError(f"riga non trovata nell'output: {inizio!r}")


# ---------------------------------------------------------------- tabelle


def tabella_rapporti(righe, titolo, nomeN, rinomina=None):
    """Tabella di stampa_tabella.m: errore e rapporto per ogni schema."""
    b = blocco(righe, titolo)
    nomi = [c.strip() for c in b[0].split("|")[1:]]
    if rinomina:
        nomi = [rinomina(n) for n in nomi]
    k = len(nomi)
    out = ["\\begin{tabular}{@{}r" + "lr" * k + "@{}}", "\\toprule"]
    out.append(
        f"{nomeN} & "
        + " & ".join(f"\\multicolumn{{2}}{{c}}{{{n}}}" for n in nomi)
        + " \\\\"
    )
    out.append(" ".join(f"\\cmidrule(lr){{{2 + 2 * j}-{3 + 2 * j}}}" for j in range(k)))
    out.append(" & " + " & ".join(["errore & rapp."] * k) + " \\\\")
    out.append("\\midrule")
    for r in b[2:]:
        celle = r.split("|")
        riga = [celle[0].strip()]
        for c in celle[1:]:
            v = c.split()
            riga.append(sci(v[0]))
            riga.append(dec(v[1], 2, graffe=False) if len(v) > 1 else "")
        out.append(" & ".join(riga) + " \\\\")
    out += ["\\bottomrule", "\\end{tabular}"]
    return out


def tabella_smorzamento(righe):
    """exp02: dt/dS^2 e |g_CN|^(Nt-1) per ogni NS."""
    b = blocco_dopo(righe, "NS      dt/dS^2")
    out = [
        "\\begin{tabular}{@{}rcc@{}}",
        "\\toprule",
        "$N_S$ & $\\dt/\\dS^2$ & $|g_{\\text{CN}}|^{N_t-1}$ \\\\",
        "\\midrule",
    ]
    for r in b:
        ns, a, g = r.split()
        out.append(f"{ns} & {sci(a)} & {sci(g)} \\\\")
    out += ["\\bottomrule", "\\end{tabular}"]
    return out


def tabella_efficienza(righe, titolo):
    """exp04: griglia di costo minimo, costo e tempo per ogni tolleranza."""
    b = blocco(righe, titolo)
    nomi = [c.strip() for c in b[0].split("|")[1:]]
    out = [
        "\\begin{tabular}{@{}lccccccccc@{}}",
        "\\toprule",
        "tol & "
        + " & ".join(f"\\multicolumn{{3}}{{c}}{{{n}}}" for n in nomi)
        + " \\\\",
        "\\cmidrule(lr){2-4} \\cmidrule(lr){5-7} \\cmidrule(lr){8-10}",
        " & " + " & ".join(["$(N_S, N_t)$ & costo & s"] * len(nomi)) + " \\\\",
        "\\midrule",
    ]
    for r in b[1:]:
        celle = r.split("|")
        riga = [tol(celle[0].strip())]
        for c in celle[1:]:
            c = c.strip()
            if c == "-":
                riga += ["--", "--", "--"]
                continue
            # formato: "0.414 s (801, 3201)    2.56e+06"
            t, resto = c.split(" s ", 1)
            griglia, costo = resto.split(")")
            riga += [griglia.strip() + ")", sci(costo), dec(t, 3, False)]
        out.append(" & ".join(riga) + " \\\\")
    out += ["\\bottomrule", "\\end{tabular}"]
    return out


def tabella_rannacher(righe):
    """exp05, parte 1: errori di call e binaria per ogni nR."""
    titolo = "{}, NS = 1601, Nt = 51: errore massimo su [E/2, 3E/2]"
    call = blocco(righe, titolo.format("call"))[1:]
    bin_ = blocco(righe, titolo.format("binaria"))[1:]
    out = [
        "\\begin{tabular}{@{}rcccccc@{}}",
        "\\toprule",
        " & \\multicolumn{3}{c}{call} & \\multicolumn{3}{c}{binaria} \\\\",
        "\\cmidrule(lr){2-4} \\cmidrule(lr){5-7}",
        "$n_R$ & prezzo & Delta & Gamma & prezzo & Delta & Gamma \\\\",
        "\\midrule",
    ]
    for rc, rb in zip(call, bin_):
        vc, vb = rc.split(), rb.split()
        assert vc[0] == vb[0], "nR diversi fra call e binaria"
        out.append(" & ".join([vc[0]] + [sci(x) for x in vc[1:] + vb[1:]]) + " \\\\")
    out += ["\\bottomrule", "\\end{tabular}"]
    return out


def tabella_esplicito_nt(righe):
    """exp06, parte 1: raggio spettrale, crescita ed errori al variare di Nt."""
    b = blocco_dopo(righe, "Nt        rho")
    out = [
        "\\begin{tabular}{@{}rccccr@{}}",
        "\\toprule",
        "$N_t$ & $\\rho(B)$ & $\\rho(B)^{N_t - 1}$ & errore massimo & "
        "errore in $S_0$ & $S$ del massimo \\\\",
        "\\midrule",
    ]
    for r in b:
        nt, rho, cr, em, e0, s = r.split()
        out.append(
            f"{nt} & {dec(rho, 4)} & {sci(cr)} & {sci(em)} & " f"{sci(e0)} & {s} \\\\"
        )
    out += ["\\bottomrule", "\\end{tabular}"]
    return out


def tabella_esplicito_soglie(righe):
    """exp06, parte 2: soglie di stabilita' su Nt."""
    b = blocco_dopo(righe, "NS     strike")
    out = [
        "\\begin{tabular}{@{}rcccccc@{}}",
        "\\toprule",
        "$N_S$ & strike & $\\Smax$ & esatta & errore $< 1$ & "
        "esatta/$\\Smax$ & esatta/strike \\\\",
        "\\midrule",
    ]
    for r in b:
        ns, a, b_, c, d, r1, r2 = r.split()
        out.append(
            f"{ns} & {dec(a, 1)} & {dec(b_, 1)} & {dec(c, 1)} & {d} & "
            f"{dec(r1, 3)} & {dec(r2, 1)} \\\\"
        )
    out += ["\\bottomrule", "\\end{tabular}"]
    return out


def tabella_esplicito_costo(righe):
    """exp06, parte 2: esplicito al limite contro CN + Rannacher."""
    # salta l'intestazione "NS | Nt errore tempo | ..."
    b = blocco_dopo(righe, "Esplicito al limite di stabilita'")[1:]
    out = [
        "\\begin{tabular}{@{}rccccccr@{}}",
        "\\toprule",
        " & \\multicolumn{3}{c}{esplicito al limite} & "
        "\\multicolumn{3}{c}{CN + R, $N_t - 1 = (N_S - 1)/4$} & \\\\",
        "\\cmidrule(lr){2-4} \\cmidrule(lr){5-7}",
        "$N_S$ & $N_t$ & errore & s & $N_t$ & errore & s & " "rapporto tempi \\\\",
        "\\midrule",
    ]
    for r in b:
        ns, n1, e1, t1, n2, e2, t2 = r.replace("|", " ").split()
        rapp = float(t1) / float(t2)
        out.append(
            f"{ns} & {n1} & {sci(e1)} & {dec(t1, 3)} & {n2} & "
            f"{sci(e2)} & {dec(t2, 3)} & {rapp:.0f} \\\\"
        )
    out += ["\\bottomrule", "\\end{tabular}"]
    return out


# ------------------------------------------------------------------- main


def tabelle(righe):
    """Nome del file -> righe della tabella."""
    nR = lambda n: f"$n_R = {n.split('=')[1].strip()}$"
    return {
        "exp01-tempo": tabella_rapporti(
            righe, "Errore in S0 contro dt (NS = 4001)", "$N_t$"
        ),
        "exp01-spazio": tabella_rapporti(
            righe, "Errore in S0 contro dS (Nt = 2001)", "$N_S$"
        ),
        "exp02-gamma-ntfisso": tabella_rapporti(
            righe, "Errore sul Gamma, raffinamento in S (Nt = 51)", "$N_S$"
        ),
        "exp02-smorzamento": tabella_smorzamento(righe),
        "exp02-delta-prop": tabella_rapporti(
            righe, "Errore sul Delta, Nt - 1 = (NS - 1)/4", "$N_S$"
        ),
        "exp02-gamma-prop": tabella_rapporti(
            righe, "Errore sul Gamma, Nt - 1 = (NS - 1)/4", "$N_S$"
        ),
        "exp03-prezzo-ntfisso": tabella_rapporti(
            righe, "Errore massimo sul prezzo in [E/2, 3E/2] (Nt = 51)", "$N_S$"
        ),
        "exp03-delta-ntfisso": tabella_rapporti(
            righe, "Errore massimo sul Delta in [E/2, 3E/2] (Nt = 51)", "$N_S$"
        ),
        "exp03-nodo": tabella_rapporti(
            righe, "Errore in S0 = E, Nt - 1 = (NS - 1)/4", "$N_S$"
        ),
        "exp04-prezzo": tabella_efficienza(
            righe, "Errore sul prezzo <= tol: griglia di costo minimo"
        ),
        "exp04-gamma": tabella_efficienza(
            righe, "Errore sul Gamma <= tol: griglia di costo minimo"
        ),
        "exp05-regime": tabella_rannacher(righe),
        "exp05-ordine": tabella_rapporti(
            righe,
            "Binaria, errore in S0 = E, Nt - 1 = (NS - 1)/4",
            "$N_S$",
            rinomina=nR,
        ),
        "exp06-nt": tabella_esplicito_nt(righe),
        "exp06-soglie": tabella_esplicito_soglie(righe),
        "exp06-costo": tabella_esplicito_costo(righe),
    }


def main():
    if len(sys.argv) != 3:
        sys.exit("uso: python3 genera_tabelle.py <output di main.m> <cartella>")
    sorgente, cartella = sys.argv[1], sys.argv[2]
    with open(sorgente, encoding="utf-8", errors="replace") as f:
        righe = f.read().splitlines()
    if "Tutti i test superati." not in righe:
        sys.exit("l'output non contiene 'Tutti i test superati.': tabelle non generate")
    data = datetime.date.fromtimestamp(os.path.getmtime(sorgente)).isoformat()
    intest = (
        f"% Generata da genera_tabelle.py dall'output di main.m del {data}: "
        "non modificare a mano.\n\n"
    )
    os.makedirs(cartella, exist_ok=True)
    for nome, t in tabelle(righe).items():
        with open(os.path.join(cartella, nome + ".tex"), "w", encoding="utf-8") as f:
            f.write(intest + "\n".join(t) + "\n")
    print(f"{len(tabelle(righe))} tabelle scritte in {cartella}/")


if __name__ == "__main__":
    main()

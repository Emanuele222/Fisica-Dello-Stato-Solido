# Fisica dello stato solido

Applicazione desktop con **36 simulazioni interattive** di fisica dello stato solido, pensata per studenti universitari. Ogni simulazione collega una **formula viva** ai parametri e al grafico: muovi un cursore e vedi cambiare insieme scena, curva e valori numerici. Accanto c'è una breve guida teorica.

Funziona senza connessione a internet su **macOS, Windows e Linux**.

**▶ [Usala subito nel browser](https://emanuele222.github.io/Fisica-Dello-Stato-Solido/)**, senza installare nulla (consigliato un computer, non un telefono), oppure scarica l'app qui sotto.

## Scarica

Vai alla pagina **[Releases](../../releases/latest)** e scarica il file del tuo sistema:

| Sistema | File |
|---|---|
| Mac con chip Apple (M1, M2, M3…) | `fisica-stato-solido-1.0.0-arm64.dmg` |
| Mac con processore Intel | `fisica-stato-solido-1.0.0-x64.dmg` |
| Windows 10/11 (64 bit) | `fisica-stato-solido-1.0.0-setup-x64.exe` |
| Linux (64 bit) | `fisica-stato-solido-1.0.0-x86_64.AppImage` |

**Mac: Intel o Apple?** Apri il menu Apple → «Informazioni su questo Mac». Se alla voce «Chip» leggi «Apple M…» scarica `arm64`; se leggi «Intel» scarica `x64`.

## Installa

L'app non è firmata con un certificato a pagamento, quindi **al primo avvio** il sistema mostra un avviso. È normale.

**macOS**
1. Apri il `.dmg` e trascina l'app nella cartella Applicazioni.
2. Al primo avvio fai clic destro (o Ctrl+clic) sull'app → **Apri** → **Apri**. Dalla volta successiva basta il doppio clic.
3. Se il sistema dice che l'app «è danneggiata», apri il Terminale e scrivi:
   ```
   xattr -cr "/Applications/Fisica dello stato solido.app"
   ```
   poi riaprila.

**Windows**
1. Avvia `fisica-stato-solido-1.0.0-setup-x64.exe`.
2. Se compare «Windows ha protetto il PC»: **Ulteriori informazioni** → **Esegui comunque**.
3. Segui l'installazione: l'app compare nel menu Start.

**Linux**
1. Rendi eseguibile il file: clic destro → Proprietà → Permessi → «Consenti l'esecuzione».
2. Aprilo con un doppio clic. Su Ubuntu 22.04 e successive potrebbe servire `sudo apt install libfuse2`.

## Contenuti

| Capitolo | Simulazioni |
|---|---|
| **Cristallografia** | Reticoli di Bravais 2D · Celle primitiva, convenzionale e di Wigner–Seitz · Reticoli cubici ed esagonale compatto · Reticolo + base: le strutture · Indici di Miller |
| **Reticolo reciproco e diffrazione** | Raggi X e legge di Bragg · Il reticolo reciproco · Laue ed Ewald · Zone di Brillouin · Fattore di struttura e diffrattogramma di polvere |
| **Modelli di trasporto** | Drude: urti e legge di Ohm · Effetto Hall · Gas di Fermi e Fermi–Dirac · Trasporto di Sommerfeld |
| **Teorema di Bloch** | La forma di Bloch · Anello di N atomi e k permessi · Quasi-impulso, k + G e velocità · È una funzione di Bloch? |
| **Teoria delle bande** | Reticolo vuoto e schemi di zona · Kronig–Penney · Elettroni quasi liberi · Legami forti · Legami forti in 2D · Metodo k·p · Pseudopotenziale · Bande reali |
| **Semiconduttori** | Bande, Fermi–Dirac e posizione di μ · Drogaggio e modello idrogenoide · Regimi in temperatura e legge di azione di massa · Trasporto, Hall e risonanza di ciclotrone |
| **Fononi** | Catena monatomica e prima zona · Catena biatomica e luce IR · Rami 3D e cristalli reali · Pacchetti d'onda · Modi normali e fononi · Calore specifico e Debye |

## Autori

Emanuele Rinna, Carlo Intini, Carlo Alberto Riva, Filippo Roberto.

Progetto universitario realizzato per la prima parte del corso di Fisica dello stato solido, tenuta dal prof. Enzo Mario Di Fabrizio.

## Crediti

Realizzata con [Electron](https://www.electronjs.org/), [React](https://react.dev/), [KaTeX](https://katex.org/), [three.js](https://threejs.org/) e [zustand](https://github.com/pmndrs/zustand), tutti distribuiti con licenza MIT.

Questa pagina contiene solo i file di installazione.


# Mappe offline di Cieli d'Italia

Mappe dell'Italia per il simulatore di volo Cieli d'Italia: rilievo, foto aeree ed edifici, una regione alla volta. Le scarica il gioco dalla mappa (tasto M). I file stanno nelle [Releases](../../releases).

## Fonti e licenze

I dati sono stati rielaborati: ritagliati, ricampionati, compressi e, per gli edifici, trasformati in modelli 3D.

- **Foto aeree**: AGEA, ortofoto 2022-2024, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- **Rilievo**: TINITALY 1.1, INGV, https://doi.org/10.13127/tinitaly/1.1, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- **Fuori dai confini, foto**: © ESA WorldCover project / contiene dati Copernicus Sentinel modificati (2021), elaborati dal consorzio ESA WorldCover, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- **Fuori dai confini, rilievo**: Copernicus DEM GLO-90, © DLR e.V. 2010-2014 e © Airbus Defence and Space GmbH 2014-2018, fornito nell'ambito di COPERNICUS dall'Unione Europea e dall'ESA; tutti i diritti riservati.
- **Confini delle regioni**: ISTAT, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), semplificati.
- **Edifici**: © OpenStreetMap contributors, Overture Maps Foundation, Microsoft. I file `*-edifici*.mappa` sono distribuiti con licenza [ODbL 1.0](https://opendatacommons.org/licenses/odbl/1-0/).

Solo per il simulatore: non usare per la navigazione vera.

## Come si costruiscono

Pagina [Actions](../../actions/workflows/mappe.yml), pulsante **Run workflow**, scrivere le regioni (oppure `centro`, `nord`, `sud`, `isole`, `tutte`) e confermare. Quelle già pubblicate si saltano. GitHub scarica le fonti, costruisce i file, li pubblica nelle Releases e aggiorna `elenco.txt`, che è l'elenco letto dal gioco. Il programma è nella cartella `generatore`.

# Erkenntnisse KW49 (30.11.–06.12.2026) – McMule-Strahlungskorrekturen AMBER

Vorwoche: `Erkenntnisse/2026-KW48_Erkenntnisse.md` · ToDo dieser Woche: `meetings/2026-KW49_ToDo.md`

## Planänderung (30.11.)

Die Produktion (Ziel 700 M Events) läuft ab jetzt mit Beamspread. Die bisherigen Samples ohne Beamspread bleiben für Analysen, ihre Statistik wird nicht weiter erhöht.

## Integrationen vom 25.11. (fertig am 27.11.)

| Lauf | NLO0 | χ² | R | χ² |
| --- | --- | --- | --- | --- |
| ξ_c = 1 (`evtgen_24_11_NLO0corrected`) | 6.73038·10⁻⁵ | 0.68 | 1.44059·10⁻⁹ | 0.91 |
| ξ_c = 0.1 (`evtgen_25_11_xi01_NLO0corrected`) | 6.73020·10⁻⁵ | 1.05 | 3.22187·10⁻⁹ | 0.84 |
| AMBER-Kinematik, mit A (`evtgen_25_11_AMBER_kinematic_NLO0corrected`) | 6.52217·10⁻⁷ | `****` | 4.52117·10⁻¹⁰ | 0.96 |
| AMBER-Kinematik, alt ohne A (`evtgen_14_11_xi1_AMBER_kinematic`) | 6.44651·10⁻⁷ | `****` | – | – |

Werte in McMule-Einheiten, aus den Worker-Logs (6 Stellen).

- **ξ_c-Unabhängigkeit:** R ist bei ξ_c = 0.1 mehr als doppelt so groß, NLO0 um denselben Betrag kleiner; NLO0 + R ist auf Log-Genauigkeit gleich. Exakter Vergleich mit pymule steht aus.
- **A-Fix in AMBER-Kinematik:** NLO0 steigt um 1.17 %.
- **χ² = `****`** heißt: Wert > 99.99, passt nicht ins Ausgabeformat. Bei NLO0 in AMBER-Kinematik sind die VEGAS-Iterationen damit untereinander nicht verträglich; der angegebene Fehler ist dann vermutlich zu klein. Noch zu prüfen.

## Beamspread in McMule (Marcos Beispiel)

- Der Beamspread wird im Userfile über `USEREVENT` eingebaut: zwei zusätzliche Zufallszahlen (`userdim = 2`) erzeugen per Box-Muller eine gaußverteilte Strahlenergie; danach werden s (`initflavour`), Flussfaktor und ξ-Grenzen neu gesetzt.
- Für unseren event-generator-Build muss das Beispiel angepasst werden (`ebeam` selbst deklarieren, `xieik` statt `xieik1/2`).
- Folge für die Weiterverarbeitung: s ist nicht mehr fest, also muss `lhe_to_root.cpp` den Boost ins Laborsystem pro Event berechnen.

## Soft-Photon-Cut in R

Ein Cut E_γ > 1 MeV in einem reinen R-Lauf verwirft auch alle FKS-Gegen-Events (diese haben E_γ = 0). Übrig bleibt die reelle Abstrahlung oberhalb von 1 MeV, also genau die physikalische 1/k-Verteilung – eine saubere Referenz für das Photonspektrum der Eventgenerierung.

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

- Der Beamspread wird im Userfile über `USEREVENT` eingebaut: zwei zusätzliche Zufallszahlen (`userdim = 2`) erzeugen per Box-Muller eine gaußverteilte Strahlenergie; danach werden s (`initflavour`), Flussfaktor und ξ-Grenzen neu gesetzt (Erklärung siehe „Begriffe: ξ, ξ_c, xicut, xieik, softcut“ und „Was im Beamspread-USEREVENT pro Event neu gesetzt wird“ weiter unten).
- Für unseren event-generator-Build muss das Beispiel angepasst werden (`ebeam` selbst deklarieren, `xieik` statt `xieik1/2`).
- Folge für die Weiterverarbeitung: s ist nicht mehr fest, also muss `lhe_to_root.cpp` den Boost ins Laborsystem pro Event berechnen.

## Soft-Photon-Cut in R

Ein Cut E_γ > 1 MeV in einem reinen R-Lauf verwirft auch alle FKS-Gegen-Events (diese haben E_γ = 0). Übrig bleibt die reelle Abstrahlung oberhalb von 1 MeV, also genau die physikalische 1/k-Verteilung – eine saubere Referenz für das Photonspektrum der Eventgenerierung.

## ξ_c-Unabhängigkeit bestätigt (30.11.)

Mit pymule (volle Genauigkeit, volle Kinematik 0.0316–4 mrad):

| | NLO0 [µb] | R [µb] | NLO0 + R [µb] |
| --- | --- | --- | --- |
| ξ_c = 1.0 | 26206.70110 ± 0.00043 | 0.56094 ± 0.00128 | 26207.26203 ± 0.00135 |
| ξ_c = 0.1 | 26206.00923 ± 0.00049 | 1.25453 ± 0.00129 | 26207.26376 ± 0.00138 |

Differenz 0.0017 ± 0.0019 µb (0.9 σ, relativ 7·10⁻⁸): NLO0 + R hängt nicht von ξ_c ab, wie von FKS erwartet. Nur die Aufteilung zwischen den Pieces NLO0 und R verschiebt sich: Bei kleinerem ξ_c wird der Bereich, in dem R subtrahiert wird (ξ < ξ_c), kleiner → R wird größer (0.56 → 1.25 µb), und NLO0 bekommt entsprechend weniger zurückaddiert (26206.70 → 26206.01 µb).

## Wirkungsquerschnitt AMBER-Kinematik (0.316 < θ_μ < 2 mrad) (30.11.)

| Lauf | NLO0 [mb] | R [mb] | NLO0 + R [mb] |
| --- | --- | --- | --- |
| neu, NLO0 mit A (`evtgen_25_11_AMBER_kinematic_NLO0corrected`) | 0.253959772 | 0.000176045 ± 2.4·10⁻⁷ | **0.254135817 ± 2.4·10⁻⁷** |
| alt, NLO0 ohne A (`evtgen_14_11_xi1_AMBER_kinematic`) | 0.251013681 | 0.000176537 ± 2.3·10⁻⁷ | 0.251190217 ± 2.3·10⁻⁷ |

- A macht in AMBER-Kinematik +1.17 % aus (A_alt = 2.9455 µb). NLO0_neu − (NLO0_alt + A_alt) = 5.8·10⁻⁴ µb, relativ 2.3·10⁻⁶ → Fix konsistent.
- **Kein LO-Piece** in diesen Läufen → Δ/LO und K-Faktor fehlen. `Code/getCS.py` überspringt LO jetzt, wenn es fehlt.
- ⚠️ **VEGAS-χ² in AMBER-Kinematik riesig:** NLO0 alt 40,000, A alt 33,000, NLO0 neu 64,000 (volle Kinematik: 0.7–1.1). Die Iterationen sind untereinander nicht verträglich; die angegebenen Fehler (~10⁻⁸ relativ) sind deshalb stark unterschätzt. Die realistische Unsicherheit ist eher ~√χ² ≈ 200× größer, also ~10⁻⁶ relativ. Ursache noch offen (Frage an Marco).
- Ergebnisdateien: `/nfs/momos/user/mleibelt/<Lauf>/30_11_AMBERkin_*_output.txt` und `*_cross_sections_with_errors_corrected.txt`.

## Log-Variablen im Userfile (30.11.)

Neue Histogramme in `userfile.f95`, `userfile_AMBER_kinematic.f95`, `userfile_Ronly_Ecut1MeV.f95`: `logEph` (−4…5.1, MeV), `logth5` (−7…−1, rad), `logth35` (−7…−1, rad), `logQsq` (0…5.3, MeV²); jeweils log10, 500 Bins. Events ohne Photon bekommen −99 (unterhalb jedes Histogramms). Gilt für künftige gen4vecs-Läufe; alte Versionen in `userfiles/Archiv/*_before_30_11_logvars.f95`.

## McMule-Eventgenerierung stürzt bei nenter = 2000 ab (30.11.)

Mit nenter = 2000 (2 M Calls pro Iteration) bricht der McMule-Eventgenerator (event-generator-Build cda91c8) nach 0.2 s mit SIGFPE (Gleitkommafehler) ab, in allen Modi (N, C, CU) und noch vor der ersten Iteration. Mit nenter = 5000 und denselben Integrationsdateien läuft er (lokal reproduziert). Vermutlich eine Division durch null bei zu wenigen Calls pro VEGAS-Zelle. **Regel: nenter ≥ 5000 verwenden.** Frage an Marco/Entwickler, ob das bekannt ist.

## Neuer Modus C und gewichteter Konverter (30.11.)

- Submit-Skripte: Modus `C` = nur Cell Resampling (McMule-Features `VC`, dmax = 1), Events bleiben gewichtet.
- `Code/lhe_to_root.cpp --weighted`: behält jedes Event mit seinem McMule-Gewicht (auch negative), kein zweites Unweighting. Getestet an 428,568 N-Events: Gewichtssumme im ROOT = Summe in der LHE (28.71). Ohne Schalter würde das Unweighting beim Parsen die meisten Events und alle negativen wegwerfen.
- Parsing: `mode=CU|N|C` in `inputs/input_mcmule_lhe_to_root.conf`, bei N/C automatisch `--weighted`.

## Beamspread des 100-GeV-M2-Myonstrahls (30.11.)

Aus der Strahldatei `/nfs/freenas/tuph/e18/project/prm/nretza/old/Input/output_compass_mu100new.root` (Tree `BeamFile`, 525,629 Teilchen; Spalten X, Y, Z, dX/dZ, dY/dZ, P):

| Teilchen | Anzahl | Mittel P | Breite |
| --- | --- | --- | --- |
| Strahlmyonen (`particleFlag == 2`) | 396,873 | 99.99 GeV | Gauß-Fit σ = 3.79 GeV (**3.8 %**), rms 3.98 GeV |
| Halo (`particleFlag == 3`) | 128,756 | 83.5 GeV | rms 20.5 GeV |

**Halo** = Myonen, die neben dem eigentlichen Strahl mitfliegen. Sie entstehen weiter stromaufwärts aus Pion- und Kaon-Zerfällen außerhalb der Strahloptik und werden daher nicht sauber fokussiert und impulsselektiert. Sie sind räumlich viel breiter verteilt und haben einen breiteren, niedrigeren Impuls. Für die Strahlbreite (Beamspread) zählen nur die Strahlmyonen (Flag 2). Im Pile-up kommen Halo-Myonen aus der Strahldatei trotzdem vor.

Die Strahlverteilung ist annähernd gaußförmig, aber etwas flacher (Exzess-Kurtosis −0.41) und durch die Strahloptik auf ~88–112 GeV begrenzt. Zum Vergleich: 3.7 % für die 160-GeV/c-Einstellung (IPAC 2021, THPAB143); ältere COMPASS-Angabe ±3–5 % RMS.

Umsetzung: `userfiles/userfile_beamspread.f95` (Gauß, σ/E0 = 3.8 %, `userdim = 2`, neues Histogramm `Ebeam`). Funktionstest (kleine LO-Integration): Ebeam-Mittel 99.6 GeV, σ 3.8 GeV, LO im Rahmen.
Die Datei ist vermutlich auch ein Kandidat für die TGEANT-Pile-up-Strahldatei (Kollegen fragen, ob das die richtige ist).

## Boost ins Laborsystem pro Event (30.11.)

Mit Beamspread hat jedes Event eine andere Schwerpunktsenergie. `Code/lhe_to_root.cpp` berechnet die Boost-Geschwindigkeit deshalb jetzt pro Event: Im Schwerpunktsystem fliegt das Proton mit −p*, also bewegt sich das Laborsystem (Proton in Ruhe) mit β = |p*| / √(p*² + m_p²). Ohne Beamspread ist das exakt der alte feste Wert (β = 0.990704); Test an `evtgen_CU_13x5000_seed75448/part_1`: dieselben 975,938 Events, Abweichungen < 10⁻⁷ GeV.

## Laufende Tests und Produktion (Stand 30.11. abends)

| Job | Zweck | Ordner (`/nfs/momos/user/mleibelt/`) |
| --- | --- | --- |
| 4879927 | nur R, E_γ > 1 MeV | `evtgen_30_11_Ronly_Ecut1MeV` |
| 4879928 | nur R, ohne Cut, log-Histogramme | `evtgen_30_11_Ronly_nocut` |
| 4879932 / 33 / 34 | Eventgenerierung N / C / CU (nenter 5000) | `evtgen_24_11_NLO0corrected/evtgen_{N,C,CU}_1x5000_seed7546{4,5,6}` |
| 4879935 | Integration NLO0 + R **mit Beamspread** | `evtgen_30_11_beamspread_NLO0R` |

## Photonspektrum: Integration korrekt, Verlust in der Eventgenerierung (01.12.)

**Ansatz A / B(a) – Integration (nur R, ξ_c = 1):** Das Photonspektrum der Integration ist **flach in log E_γ** (~1/k), wie physikalisch erwartet: dσ/dlog₁₀E_γ ≈ 0.69 µb pro Dekade von 1 MeV bis ~300 MeV, darüber ein Maximum um ~10 GeV (harte, kollineare Photonen, durch den Boost ins Labor verschoben), Abfall am kinematischen Limit ~100 GeV. Unter 1 MeV im Mittel gleiches Niveau, aber verrauscht (einzelne Punkte mit großem Gewicht). Mit Cut E_γ > 1 MeV ist das Spektrum oberhalb 1 MeV identisch; σ_R(Cut) = 4.023 µb vs. σ_R(ohne Cut) = 0.560 µb, weil der Cut die negativen Gegen-Events entfernt.
Plots: `/nfs/momos/user/mleibelt/McMule_Results/Figures/01_12_Ronly_photon/` (logEph, logth5, logth35). Skript: `Code/plot_Ronly_photon.py`.

**Ansatz B(b) – Eventgenerierung N / C / CU** (gleiche Integration, nenter 5000, itmx 20):

| Modus | Events | Photon-Events | Photon-Anteil am Gesamtgewicht |
| --- | --- | --- | --- |
| N (gewichtet) | 87,090,647 | 1,791 | 0.0109 % |
| C (Resampling) | 87,085,074 | 1,790 | 0.0098 % |
| CU (Resampling + Unweighting) | 1,270,202 | 84 | 0.0066 % |

Photondichte pro Dekade (Anteil am Gesamtgewicht), Referenz = Integration / σ_NLO:

| log₁₀(E_γ/MeV) | Integration | N | C | CU |
| --- | --- | --- | --- | --- |
| 0–1 (1–10 MeV) | 2.7·10⁻⁵ | 0 | 0 | 0 |
| 1–2 (10–100 MeV) | 2.6·10⁻⁵ | 2.0·10⁻⁵ | 1.0·10⁻⁵ | 3.9·10⁻⁶ |
| 2–3 (0.1–1 GeV) | 2.8·10⁻⁵ | 3.9·10⁻⁵ | 2.5·10⁻⁵ | 7.9·10⁻⁶ |
| 3–4 (1–10 GeV) | 4.2·10⁻⁵ | 2.5·10⁻⁵ | 3.4·10⁻⁵ | 3.3·10⁻⁵ |

**Schlussfolgerungen:**
1. Die Integration (McMule-Physik) ist korrekt; das Problem entsteht erst bei der Eventgenerierung.
2. **Schon N hat unterhalb ~10 MeV keine Photonen** – der Verlust beginnt also vor C und U. Vermutung: Der Generator sampelt nach dem VEGAS-Gitter der Integration. Im weichen Bereich ist das R-Integrand nach der FKS-Subtraktion klein, dort liegen wenige Gitterpunkte; weiche Photonen kommen nur als seltene Events mit großem Gewicht vor. Mit 87 M Events (vs. 9·10⁹ Calls in der Integration) erwischt man sie praktisch nie.
3. C verliert zusätzlich ~10 % des Photon-Gewichts, U weitere ~30 % (vor allem 10 MeV–1 GeV). Oberhalb ~1 GeV stimmen alle Modi grob mit der Integration überein.
4. Für 200-MeV-Photonen (Ziel) ist das CU-Sample damit um einen Faktor ~3 zu niedrig und statistisch sehr dünn (84 Photonen in 1.27 M Events).

**Idee (für Marco):** Photon-Events gezielt aus einem eigenen R-Lauf mit Cut (z. B. E_γ > 1 MeV oder > 100 MeV) erzeugen – dort sind alle Gewichte positiv und die Photonen werden effizient gesampelt – und den Bereich unter dem Cut aus NLO0 + R(unter Cut) nehmen (Slicing auf Event-Ebene). Ob McMule dafür einen vorgesehenen Weg hat, ist die Frage nach dem „bevorzugten Phasenraum“.

Anteil der erwarteten Photonen pro Dekade (Sample / Integration): 1–10 MeV und darunter: 0 % in allen Modi; 10–100 MeV: N 75 %, C 37 %, CU 15 %; 0.1–1 GeV: N 143 %, C 91 %, CU 29 %; 1–10 GeV: 60 / 82 / 79 %; 10–100 GeV: 80 / 92 / 68 % (große Fehler unterhalb 1 GeV: nur einzelne Events). Plot: `01_12_photon_N_C_CU_ratio_per_decade.png` (Skript `Code/plot_photon_ratio_N_C_CU.py`).

Plot: `/nfs/momos/user/mleibelt/McMule_Results/Figures/01_12_photon_N_C_CU/01_12_photon_N_C_CU_logEph.png`, Zahlen: `.../Vals/01_12_photon_N_C_CU/`. Skript: `Code/compare_photon_N_C_CU.py`.

## Photon-Events pro Bin und Vergleich mit dem alten linearen Histogramm (01.12.)

- **Alter Lauf ohne log-Variablen** (R aus `evtgen_24_11_NLO0corrected`, lineares `Eph` mit 202-MeV-Bins, umgerechnet mit dσ/dlog₁₀E = ln(10)·E·dσ/dE): stimmt oberhalb ~300 MeV genau mit den neuen log-Histogrammen überein. Unterhalb ist er blind, weil der erste Bin (0–202 MeV) alle weichen Photonen und die Gegen-Events (E_γ = 0) enthält. → Das flache Spektrum war schon immer da, man konnte es nur nicht sehen.
- **Photon-Events pro Bin (ungewichtet)** in log₁₀E-Bins der Breite 0.1:

| Sample | Events | Photon-Events | kleinstes E_γ | < 10 MeV | 10 MeV–1 GeV | 100–300 MeV |
| --- | --- | --- | --- | --- | --- | --- |
| N (1 Job) | 87.1 M (gewichtet) | 1,791 | 26.5 MeV | 0 | 57 | 18 |
| C (1 Job) | 87.1 M (gewichtet) | 1,790 | 14.1 MeV | 0 | 39 | 7 |
| CU (1 Job) | 1.27 M | 84 | 11.5 MeV | 0 | 15 | 3 |
| CU 18.3 M (13 Jobs) | 18.3 M | 1,083 | 2.4 MeV | 2 | 256 | 77 |

  N und C sampeln Photonen vor allem bei hohen Energien (dort mit kleinen Gewichten). Für eine Photon-Studie bei 200 MeV liefert selbst das 18-M-Sample nur 77 Photonen zwischen 100 und 300 MeV.
- Plots: `/nfs/momos/user/mleibelt/McMule_Results/Figures/01_12_Ronly_photon/01_12_Ronly_photon_logEph.png` (mit altem Lauf), `.../01_12_photon_N_C_CU/01_12_photon_counts_per_bin.png`. Skripte: `Code/plot_Ronly_photon.py`, `Code/plot_photon_counts.py`.
- Einzel-Analysen mit `analyze_mcmule_evtgen.py`: `.../Figures/01_12_evtgen_{N,C,CU}_analysis/`.

## Pile-up in TGEANT (01.12., Martin Hoffmann)

- Richtige Strahldatei: `output_compass_mu100.dat` aus https://gitlab.cern.ch/amber/configs/beamfiles (CERN-Login nötig). Liegt in `/nfs/momos/user/mleibelt/TGEANT_runs/beamfiles/`, binär, 525,629 Teilchen = dieselbe Strahldatei wie die ROOT-Version, aus der σ = 3.8 % für den Beamspread stammt.
- Im TGEANT-Code geprüft: Mit dem ROOTFile-Plugin kommt das eigentliche Event aus der McMule-ROOT-Datei (inkl. Photon, PDG 22, falls vorhanden); die Strahldatei liefert nur die Pile-up-Myonen (`useBeamfile` und `usePileUp`).
- Pile-up erzeugt nur zusätzliche Strahlmyonen. Bei 2 MHz und ±104.28 µs (TPC-Einstellung) sind das ~400 pro Event.
- **Laufzeit:** Myonen zu simulieren ist schnell; teuer sind die TPC-Signale (`generateEvents`, `generatePadResponse`) und elektromagnetische Schauer von Photonen in den Kalorimetern. Das Pile-up-Zeitfenster geht daher vermutlich wenig in die Laufzeit ein.
- **Zeitfenster fürs Kalorimeter:** an der Signallänge orientieren, Größenordnung 100–1000 ns (Martins Schätzung).
- Testlauf mit den bisherigen Einstellungen (±104 µs, TPC an): Job-Array 4879937, 10 Batches, `/nfs/momos/user/mleibelt/TGEANT_runs/output/PILEUPTEST_01_12_18M_10batches`.

## Beamspread-Integration und TGEANT mit Pile-up (02.12.)

- **Integration mit Beamspread** (`evtgen_30_11_beamspread_NLO0R`, σ/E₀ = 3.8 %, ξ_c = 1): NLO0 χ² = 0.96, R χ² = 1.47.
  σ_NLO = NLO0 + R = **26.32142 ± 0.00003 mb** (volle Kinematik 0.0316–4 mrad), ohne Beamspread 26.20726 mb → **+0.44 %**.
- **TGEANT mit Pile-up für das 18.3-M-Sample** (ohne Beamspread): 18,299 + 10 Test-Batches, alle fehlerfrei, im Mittel 19.7 min CPU pro Batch, 2.4 TB (`/nfs/momos/user/mleibelt/TGEANT_runs/output/NLO_CU_24_11_18M_pileup`). Laufzeit 17:02–05:52 mit bis zu 500 Jobs gleichzeitig.
- **Eventgenerierung mit Beamspread** (2 CU-Jobs, nenter 5000): 2,804,116 Events, 161 mit Photon (0.0057 %, wie ohne Beamspread). Strahlenergie im Labor Mittel 99.71 GeV, rms 3.80 GeV (3.82 %) → der Beamspread kommt korrekt in den Events an; der Boost pro Event in `lhe_to_root.cpp` funktioniert (elastisch Q²_μ = Q²_p bis 6·10⁻¹⁴). Der Mittelwert liegt leicht unter 100 GeV, weil die Verteilung mit dem Wirkungsquerschnitt gewichtet ist.


## Meeting 02.12. – Antworten und Photon-Cut-Scan (03.12.)

- **Marco:** In McMule gibt es keinen Soft-Photon-Cut (`softcut` = −1 für `mp2mpR` ist gewollt). Slicing (eigener R-Lauf mit Photon-Cut + Rest) ist nicht der Weg.
- **Piece A = Vakuumpolarisation** (Maria).
- **Beamspread ist Teil der Produktion**, kein Nebenkapitel: die 700 M Events werden mit Beamspread simuliert.
- **Photonproblem (Maria):** Am ξ_c liegt es nicht (ξ_c-Test 0.9 σ). Nach der Integration ist das Spektrum korrekt mit Plateau. Das R-Piece ohne Photon-Energie-Cut hängt aber vom ξ-Cut ab (ein anderes ξ als ξ_c).
- **Photon-Cut-Scan** gestartet: R-only-Integrationen mit E_γ(lab) > 10⁻⁴, 10⁻³, 10⁻², 10⁻¹, 10 MeV (dazu der vorhandene 1-MeV-Lauf). Ziel: Zuwachs von σ_R pro Dekade im Cut. Bei einem 1/k-Spektrum mit 0.69 µb pro Dekade wächst σ_R logarithmisch: erwartet ≈ 3.3 / 4.02 / 4.7 / 5.4 / 6.1 / 6.8 µb für 10 / 1 / 10⁻¹ / 10⁻² / 10⁻³ / 10⁻⁴ MeV.
- **Ein Photon oder mehrere?** McMule bei NLO: R hat immer genau ein reelles Photon, mehrere erst ab NNLO (RR). Physikalisch ist die Photonzahl poissonverteilt. Pro Dekade E_γ liegt die Wahrscheinlichkeit für ein Photon hier bei 0.69 µb / 26.2 mb ≈ 3·10⁻⁵ pro Event; zwei Photonen sind nochmals um einen Faktor dieser Größenordnung seltener, also vernachlässigbar. Die 1-Photon-Näherung bricht erst zusammen, wenn (Anzahl Dekaden × 3·10⁻⁵) ~ 1 wird (dann Exponentiation/YFS-Resummation), d. h. für realistische Cuts nie.
- Crash-Logs der nenter-2000-Läufe gesichert in `/nfs/momos/user/mleibelt/McMule_Results/Logs/30_11_nenter2000_crash/` (Testordner gelöscht).

## Absturz bei nenter = 2000 erklärt – und warum die Eventgenerierung kaum Photonen hat (03.12.)

- **Verteilung der Calls auf die Pieces** (`GENERATEMCMULE`, `mcmule_header.f95`): Jedes Piece bekommt pro Iteration `ncall_i = int(ncall · |σ_i| / Σ|σ_j|)` Calls, wobei σ_i der *Netto*-Wert aus der Integration ist (`avgi`). Für `evtgen_24_11_NLO0corrected`: σ_NLO0 = 6.73038·10⁻⁵, σ_R = 1.44059·10⁻⁹ (McMule-Einheiten) → **Anteil R = 2.14·10⁻⁵**.
- **Absturz:** In `PREPARE_VEGAS` (`vegas_m.f95`) wird im Sampling-Modus `ng = int((ncall_i/50)^(1/ndim))` gesetzt (50 Events pro Zelle), danach `k = ng^ndim` und `npg = ncall_i / k`. Bei nenter = 2000 ist ncall_R = int(2·10⁶ · 2.14·10⁻⁵) = 42 < 50 → ng = 0 → k = 0 → **Integer-Division durch 0 = SIGFPE** (sofort nach dem Laden, 0.24 s). Bei nenter = 5000: ncall_R = 107, ng = 1. Grenze: nenter ≥ 2337.

  | nenter | R-Calls pro Iteration | R-Punkte pro Job (itmx 20) |
  |---|---|---|
  | 2000 | 42 → Absturz | – |
  | 5000 | 107 | 2,140 |
  | 10000 | 214 | 4,280 |
  | 20000 | 428 | 8,560 |

- **Bedeutung für das Photonproblem:** Pro Job (87 M Events) werden nur ~2,140 R-Phasenraumpunkte erzeugt. Nur diese Punkte können ein Photon haben. Das N-Sample hatte 1,791 Photon-Events (der Rest fällt aus den Cuts) → passt. Weil R nach dem Netto-Wert verteilt wird (Events und Gegen-Events heben sich fast auf), ist R massiv untersampelt: jedes R-Event trägt ein großes Gewicht, und der weiche Bereich bekommt von den ~2,000 Punkten praktisch nichts ab (keine Photonen < 10 MeV). Cell Resampling und Unweighting verlieren dann zusätzlich Photonen, weil sie diese wenigen schweren Events mit den vielen NLO0-Events in denselben Zellen mitteln.
- **Konsequenz:** Mehr nenter skaliert die Photonzahl nur linear (für ~100× mehr Photonen bräuchte man ~100× mehr Events). Sinnvoller wäre es, **R in der Generierung zu übersampeln**: einen größeren Anteil `prob` für R setzen; die Gewichte korrigieren das über `xjac = 1/prob` automatisch. Das ist aber eine Änderung am Generator-Code → mit Marco besprechen.

## Negative Events nach CU (03.12.)

- CU (Cell Resampling + Unweighting) lässt einen kleinen Rest an Events mit Gewicht −1 übrig. `lhe_to_root.cpp` verwirft sie bisher.
  - 18.3 M ohne Beamspread: 25 von 18,318,056 (1.4·10⁻⁶); der Generator musste 18,223 negative gewichtete Events resampeln (1.6·10⁻⁵ aller Events), bei 70 war die Zelle größer als dmax = 1.
  - 2.8 M mit Beamspread: 72 von 2,819,572 (2.6·10⁻⁵, ~19× mehr); 402 von 2,788 Zellen zu groß. Vermutlich, weil `EVENT_DISTANCE` nur E_μ und θ_μ verwendet, die Strahlenergie aber jetzt variiert.
- Die negativen Events (Beamspread-LHE geprüft) haben **alle kein Photon**; alle 161 Photon-Events sind positiv. Im LHE hat das Photon PDG-Code 0.
- Sie liegen **alle bei großem Q²** (Median 3.8·10⁻³ GeV² gegenüber 2·10⁻⁵ GeV² für alle Events), also dort, wo VEGAS dünn sampelt. Anteil pro Q²-Bin:

  | Q² [GeV²] | alle | negativ | Anteil |
  |---|---|---|---|
  | < 8·10⁻⁵ | 2,475,546 | 0 | 0 |
  | 8·10⁻⁵ – 2.9·10⁻⁴ | 247,710 | 1 | 4·10⁻⁶ |
  | 2.9·10⁻⁴ – 10⁻³ | 69,838 | 9 | 1.3·10⁻⁴ |
  | 10⁻³ – 3.7·10⁻³ | 19,300 | 26 | 1.3·10⁻³ |
  | 3.7·10⁻³ – 1.3·10⁻² | 5,472 | 27 | 4.9·10⁻³ |
  | 1.3·10⁻² – 0.17 | 1,706 | 9 | 5·10⁻³ – 10⁻² |

- **Zählraten:** Gesamtzahl unkritisch (2.6·10⁻⁵). Pro Bin bei großem Q² erhöht das Verwerfen die Rate um bis zu ~0.5–1 %. Bei 2.8 M Events ist das noch ~0.4 σ, bei 700 M Events (statistischer Fehler ~0.09 % in diesen Bins) eine Verzerrung von ~5 σ. → Negative Events müssen mit Gewicht −1 in die Histogramme, statt verworfen zu werden.

## Photon-Cut: Erwartung vs. McMule (Maria, 03.12.)

- **Theoretisch (Slicing-Bild):** Mit einem Photon-Energie-Cut ε teilt man die reelle Abstrahlung auf. Photonen oberhalb ε sind in R, der weiche Teil unterhalb ε wird analytisch integriert und zur virtuellen Korrektur geschlagen. Bei **kleinerem ε** erwartet man daher eine **größere σ_R** (wächst ~ ln(1/ε)) und eine **kleinere (negativere) σ_NLO0**. Die Summe bleibt unabhängig von ε.
- **In McMule ist NLO0 aber unabhängig vom Photon-Cut.** McMule verwendet FKS statt Slicing: Der weiche Gegenterm, der in NLO0 analytisch integriert wird, hängt nur von ξ_c ab, nicht von einem Photon-Energie-Cut im Userfile. Der Photon-Cut im Userfile wirkt nur auf die Events, die durch die Messfunktion laufen, also auf R (Events mit Photon und deren Gegen-Events bei ξ = 0).
  - Konsequenz: σ_R(E_γ > ε) aus den Cut-Läufen ist direkt der physikalische Wirkungsquerschnitt für „ein Photon oberhalb ε“. NLO0 + R(E_γ > ε) ist dagegen keine physikalische Größe. Der Wirkungsquerschnitt für „kein Photon oberhalb ε“ wäre NLO0 + R(E_γ < ε), also R mit umgekehrtem Cut.
  - Achtung: Den Photon-Cut nie zusammen mit NLO0 laufen lassen. NLO0-Events haben kein Photon (E_γ = 0) und würden alle verworfen.

## Beim Parsing (LHE → ROOT) verworfene Events (03.12.)

`lhe_to_root.cpp` verwirft im CU-Modus Events an zwei Stellen:
1. **Negative Events** (Gewicht < 0): komplett verworfen (siehe „Negative Events nach CU“).
2. **Zweites Accept/Reject-Unweighting** – Schritt für Schritt:
   - CU liefert Events mit „Gewicht 1“, aber nur *innerhalb einer Iteration* exakt gleich. Der Generator rechnet in 20 Iterationen. Jede Iteration normiert ihre Events für sich: Gewicht = (Schätzung von σ aus dieser Iteration) / (Zahl der Events dieser Iteration). Diese Schätzung schwankt statistisch von Iteration zu Iteration.
   - Deshalb hat das LHE genau **20 verschiedene Gewichte**, z. B. im Beamspread-Sample 5.7789·10⁻⁵ … 5.8388·10⁻⁵ (Spanne 1 %).
   - `lhe_to_root.cpp` will exakt Gewicht 1 und würfelt deshalb nochmal: Jedes Event wird mit Wahrscheinlichkeit w/w_max behalten. Die Iteration mit dem größten Gewicht behält alles, eine Iteration mit 1 % kleinerem Gewicht verliert zufällig 1 % ihrer Events. Im Mittel sind das 0.55 % (mit Beamspread) bzw. 0.07 % (ohne).
   - **Bild:** 20 Messreihen mit leicht unterschiedlicher Kalibrierkonstante (0.99 … 1.00). Statt in den Reihen mit 0.99 zufällig 1 % der Messpunkte wegzuwerfen, kann man alle behalten, denn der Unterschied ist nur Rauschen der Normierung.
   - Das Wegwerfen verzerrt nichts (rein zufällig), kostet aber Statistik. Alle Iterationen sampeln dieselbe Physik. Behält man alle positiven Events mit Gewicht 1, bleibt die Form der Verteilungen richtig, und die Normierung kommt ohnehin aus σ_gesamt / N_Events.

| Sample | LHE-Events | negativ | Accept/Reject | ROOT-Events | verworfen gesamt |
|---|---|---|---|---|---|
| 18.3 M ohne Beamspread | 18,318,056 | 25 | 13,533 | 18,304,498 | **0.07 %** |
| 2.8 M mit Beamspread | 2,819,572 | 72 | 15,384 | 2,804,116 | **0.55 %** |

- Mit Beamspread wird ~8× mehr verworfen, weil die Gewichte zwischen den Iterationen stärker schwanken.
- Der Verlust durch Accept/Reject ist reine Statistik (keine Verzerrung). Alternativ könnte man alle Events mit w/⟨w⟩ als Gewicht behalten (kein Verlust).
- Die negativen Events verzerren dagegen die Bins bei großem Q² (bis 0.5–1 %) → mit Gewicht −1 behalten.

## Photonen im Beamspread-Sample (03.12.)

2,804,116 Events (2 CU-Jobs, nenter 5000, itmx 20), 161 Photon-Events, kleinste Photonenergie 28 MeV:

| E_γ | 10–100 MeV | 100–300 MeV | 0.3–1 GeV | 1–10 GeV | 10–100 GeV |
|---|---|---|---|---|---|
| Photonen (2.8 M) | 4 | 16 | 27 | 77 | 37 |
| hochgerechnet auf 700 M | ~1,000 | ~4,000 | ~6,700 | ~19,000 | ~9,200 |

Die Photonzahl wächst nur linear mit der Eventzahl (R bekommt nur 2·10⁻⁵ der Calls, siehe „Absturz bei nenter = 2000“). Unter ~20 MeV kommen auch bei 700 M praktisch keine Photonen.

## ECAL2-Strahlloch und Photon-Akzeptanz (03.12.)

- Modulkarte aus TGEANT (`share/dvcs_2016/calorimeter_dvcs2016.xml`, verwendet in `settings_Mary_root.xml`): ECAL2 besteht aus 64 × 48 Positionen (GAMS, RHGAMS, Shashlik; Raster 38.3 mm), davon fehlen **10 × 10 Module = 383 × 383 mm Strahlloch**.
- Relativ zur ECAL2-Position (Labor x = 450 mm, y = −3.968 mm, z = 33.252 m): aktive Fläche |x_rel| < 1225.6 mm, |y_rel| < 919.2 mm; **Loch bei x_rel = 0…383 mm, |y_rel| < 191.5 mm**, also Labor x = 450…833 mm. Dort läuft der von SM1/SM2 nach +x abgelenkte Strahl durch. Den Aluminium-Lochrahmen setzt TGEANT (`T4ECAL2.cc`) an dieselbe Stelle (+192 mm).
- **Photonen werden nicht abgelenkt** und treffen ECAL2 bei Labor x ≈ 0, also x_rel ≈ −450 mm, auf Module. Auch sehr vorwärtsgerichtete ISR-Photonen gehen deshalb **nicht** durchs Loch. Ins Loch kämen nur Photonen mit θ_x ≈ +12…23 mrad. Außerhalb von ECAL2 landen nur Photonen mit |θ| ≳ 21–25 mrad. Test: 81/81 Photonen (Beamspread-Sample) treffen die aktive Fläche.
- Neue Branches in `lhe_to_root.cpp`: `photonHitsECAL2`, `photonInECAL2Hole`. `eventID` heißt jetzt `entryInFile`.

## Warum Cell Resampling Photonen verliert – und warum das Photon in `EVENT_DISTANCE` gehört (03.12.)

> **Korrektur (03.12., später am Tag):** Das Beispiel unten (Photon-Event und Gegen-Event in derselben Zelle) gilt **ohne Beamspread nur für weiche Photonen (≲ 5–10 MeV)**. Wegen der Energiebilanz E_μ' ≈ E_beam − T_p − E_γ hat ein 200-MeV-Photon-Event ~200 MeV weniger Myonenergie als jedes Event ohne Photon bei gleichem θ_μ (die elastische Linie E'(θ) ändert sich über 15 µrad nur um ~0.2 MeV). Bei 5 MeV Skala ist es also ~40 Einheiten entfernt und liegt nie mit photonlosen Events in einer Zelle. Das passt dazu, dass N und C gleich viele Photon-Events haben.
> **Mit Beamspread** ist das anders: Ein Event ohne Photon mit 200 MeV kleinerer Strahlenergie hat dieselbe Myonenergie → dann kann das unten beschriebene Mischen auch harte Photonen treffen. Das ist die eigentliche Motivation für den `EVENT_DISTANCE`-Vorschlag.
> Der Hauptgrund für die fehlenden Photonen ohne Beamspread ist vermutlich die Sampling-Dichte (siehe „Warum VEGAS weiche Photonen kaum sampelt“).

**Was Cell Resampling macht:** Nach dem Sampeln gibt es Events mit negativem Gewicht (vor allem die FKS-Gegen-Events von R und Teile von NLO0). Für jedes negative Event sucht der Generator die nächsten Nachbarn, bis die Summe der Gewichte in dieser „Zelle“ positiv ist. Dann bekommt jedes Event der Zelle das Gewicht w_j → (Σw / Σ|w|) · |w_j|. Alle Gewichte haben danach dasselbe Vorzeichen, und die Summe in der Zelle bleibt gleich.

**Warum das erlaubt ist – und wann nicht:** Das Umverteilen ist für eine Observable nur dann harmlos, wenn alle Events einer Zelle für diese Observable (fast) gleich aussehen. Dann ist es egal, welches Event das Gewicht trägt. „Gleich aussehen“ definiert `EVENT_DISTANCE`, und die benutzt nur E_μ und θ_μ. Für alle Myon-Verteilungen ist das Resampling deshalb korrekt.

**Das Problem mit Photonen:** Ein Photon-Event mit E_γ = 200 MeV und ein Event ohne Photon (z. B. sein FKS-Gegen-Event oder ein NLO0-Event) können fast dieselben E_μ und θ_μ haben. Für `EVENT_DISTANCE` sind sie Nachbarn und landen in derselben Zelle. Beim Mitteln wandert Gewicht vom Photon-Event auf die Events ohne Photon:
- Beispiel: Photon-Event +10, Gegen-Event −8 in einer Zelle. Summe +2, Σ|w| = 18. Danach hat das Photon-Event +10·2/18 = +1.1 und das Event ohne Photon +8·2/18 = +0.9.
- Für die Myon-Verteilung ist das egal, die Summe +2 sitzt am selben (E_μ, θ_μ). Im Photonspektrum fehlen aber 0.9 von 2, also fast die Hälfte.
- Das passt zu den Daten: N und C haben fast gleich viele Photon-*Events* (1,791 / 1,790), aber in C sind ihre *Gewichte* kleiner. Im anschließenden Unweighting überleben leichte Events seltener → CU verliert zusätzlich.

**Warum das Photon in `EVENT_DISTANCE` gehört:** Wenn die Distanz auch das Photon kennt (z. B. E_γ oder den Photon-Impuls), sind ein 200-MeV-Photon-Event und ein Event ohne Photon weit voneinander entfernt und kommen nicht mehr in dieselbe Zelle. Dann bleibt das Photon-Gewicht beim Photon. Nur wirklich weiche Photonen (E_γ → 0) lägen dann noch nahe an ihrem Gegen-Event. Dort ist das Zusammenlegen physikalisch richtig, weil sich genau diese weichen Beiträge in der FKS-Subtraktion aufheben sollen und ein Detektor sie nicht sieht.

Status: Hypothese, passt zu N/C/CU. Der Übersampling-Test (Job 4879946) prüft den anderen Teil (zu wenige R-Punkte). Bleibt CU danach deutlich unter 100 %, ist das Resampling die Ursache → Frage an Marco.

## Verluste beim Parsing vermeiden (03.12.)

- Die positiven CU-Gewichte haben genau 20 verschiedene Werte, **einen pro Iteration** (5.7789–5.8388·10⁻⁵). Das zweite Accept/Reject in `lhe_to_root.cpp` gleicht also nur die statistisch schwankende Normierung der Iterationen aus. Weil jede Iteration dieselbe Verteilung sampelt, kann man alle positiven Events mit Gewicht 1 behalten, ohne die Form zu verzerren (die Normierung kommt aus σ/N) → keine 0.55 % Verlust.
- TGEANT liest kein Event-Gewicht (`T4ROOTFileEvent.cc`: nur Vertex und Vierervektoren). Negative Events daher am saubersten als eigenes Sample durch TGEANT schicken und in der Analyse abziehen (bei 700 M mit Beamspread ~18,000 Events).

## Begriffe: ξ, ξ_c, xicut, xieik, softcut (03.12.)

Im McMule-Code (`integrands.f95`) gibt es mehrere „ξ“. Sie sind leicht zu verwechseln:

| Name | Was es ist | Wo gesetzt | Bei uns |
|---|---|---|---|
| **ξ** (`xiouts(1)`) | Photonenergie-Variable eines Events: ξ = 2E_γ/√s (CMS) | pro Event aus dem Phasenraum | 0 … ξ_max |
| **ξ_max** | größtmögliches ξ: 1 − (m_μ + M_p)²/s | aus s | ≈ 0.99 |
| **xinormcut** | Eingabeparameter von uns: ξ_c als Bruchteil von ξ_max. Steht als `X1.00000` im Dateinamen und als „xi“ in `inputstrings` | bei der Integration | 1 (Tests: 0.1) |
| **ξ_c = `xicut`** | FKS-Grenze im **R-Piece**: unterhalb ξ_c wird das Gegen-Event abgezogen. `xicut = xinormcut · ξ_max` | `initpiece('mp2mpR')` | = xinormcut · ξ_max |
| **ξ_c = `xieik`** | dieselbe Grenze im **NLO0-Piece**: der dort analytisch zurückaddierte weiche („eikonale“, daher *eik*) Teil gilt für ξ < ξ_c | `initpiece('mp2mpNLO0'/'F')` | = xinormcut · ξ_max |
| `delcut` / xinormcut2 | zweiter Parameter (`D1.00000` im Dateinamen), nur für NNLO (zwei Photonen) | – | bei NLO ohne Wirkung |
| **`softcut`** | technischer Schnitt im R-Piece: Punkte mit ξ < softcut werden übersprungen (numerische Stabilität). Das ist **der ausgeschaltete** | Default | **−1 = aus** für `mp2mpR` (andere Prozesse 10⁻¹⁰) |

- **xicut und xieik sind dasselbe ξ_c**, nur in zwei verschiedenen Pieces. Sie müssen gleich sein, sonst stimmt NLO0 + R nicht. Das physikalische Ergebnis NLO0 + R hängt nicht von ξ_c ab (ξ_c-Test: 0.9 σ), die Aufteilung zwischen den Pieces schon.
- **`softcut` ist kein ξ_c**, sondern ein harter Abschneider, und der ist bei uns aus. Es gibt also keinen Soft-Photon-Cut (bestätigt von Marco).
- Der **Photon-Energie-Cut im Userfile** (E_γ(lab) > ε, nur im Photon-Cut-Scan) ist wieder etwas anderes: ein Messschnitt in `pass_cut`, der nur auf die R-Events wirkt.

## Was im Beamspread-USEREVENT pro Event neu gesetzt wird (03.12.)

Mit Beamspread hat jedes Event eine andere Strahlenergie, also ein anderes s. Alles, was von s abhängt, muss pro Event neu berechnet werden (`userfile_beamspread.f95`, Zeilen 195–199):
- **`initflavour("mu-p", s)`:** setzt s (`scms`) und damit die Kinematik für den Phasenraumgenerator.
- **Flussfaktor `fluxfac = 1 / (2 √λ(s, m_μ², M_p²))`:** Normierung des Wirkungsquerschnitts, σ = Flussfaktor × ∫|M|² dΦ. Er ist 1/(4 · Relativimpuls · Energie) der einlaufenden Teilchen und hängt von s ab. λ(a,b,c) = a² + b² + c² − 2ab − 2ac − 2bc ist die Källén-Funktion.
- **ξ-Grenzen `xicut` und `xieik`:** ξ_c = xinormcut · (1 − (m_μ + M_p)²/s) hängt über ξ_max von s ab. Ohne Neuberechnung würden R (xicut) und NLO0 (xieik) mit der FKS-Grenze für 100 GeV rechnen, obwohl das Event z. B. 96 GeV hat. Subtraktion und Zurückaddieren würden dann nicht mehr zusammenpassen.

## Übersampeln – ganz einfach erklärt (03.12.)

**Bild: Umfrage in einer Stadt.** 1 Million Einwohner, davon nur 20 Rothaarige (= Photon-Events). Man will etwas über die Rothaarigen lernen (z. B. ihre Größe = das Photonspektrum).
- **Bisher:** McMule fragt 100,000 zufällige Leute → im Schnitt nur 2 Rothaarige → über Rothaarige weiß man fast nichts. So geht es dem Photonspektrum: R bekommt nur 2·10⁻⁵ aller Punkte, unter 10 MeV gar keine.
- **Übersampeln:** Man fragt gezielt 50× mehr Rothaarige (100 statt 2). Damit die Stadtstatistik stimmt, zählt jeder Rothaarige nur 1/50 (= Gewicht). Der Anteil an der Stadt bleibt richtig (100 × 1/50 = 2), aber über Rothaarige weiß man 50× mehr.
- **Unweighting (U) danach:** Am Ende soll jede Person gleich zählen (Gewicht 1). Von den 50 „leichten“ Rothaarigen darf man nur jeden 50. behalten → im fertigen Sample ist der Photonanteil wieder genau wie in der Natur. Die übrig gebliebenen Photonen wurden aber aus 50× mehr Kandidaten ausgewählt.
- **Warum nicht einfach mehr nenter?** Mehr nenter = die ganze Stadt öfter befragen → 50× mehr Rothaarige, aber auch 50× mehr von allen anderen = 50× Rechenzeit. Übersampeln befragt nur die Rothaarigen öfter.

**Wo passiert das „1/50“?** Direkt beim Erzeugen jedes Events in VEGAS: Jedes Event bekommt das Gewicht f(x) · Jacobi-Faktor / prob_piece (`PREPARE_VEGAS`: `xjac = 1/prob`). Gleichzeitig bekommt das Piece `ncall · prob` Punkte. Wird prob_R × 50 gesetzt, gibt es 50× mehr R-Punkte, und jeder hat automatisch 1/50 Gewicht. Das passiert schon im gewichteten Output (N), vor C und U.

**nenter, itmx und die Stellschraube:**
- In der **Integration** gibt man die Statistik pro Piece einzeln an (`--stat R,10000,25,40000,50`).
- In der **Eventgenerierung** gibt man nenter und itmx nur **einmal für alle Pieces zusammen** an (`submit_nlo_jobs.sh NCU 5000 20 …`). Pro Iteration gibt es `ncall = 1000·nenter` Punkte, verteilt nach prob_i = |σ_i| / Σ|σ|. Die prob-Werte nimmt McMule automatisch aus den Integrationsergebnissen (`.mcmule`-Dateien), man kann sie nicht einstellen. itmx = Anzahl der Iterationen, gleich für alle.
- **Die Übersampling-Stellschraube** gibt es in McMule nicht. Im Test ist es die Umgebungsvariable `MCMULE_OVERSAMPLE_R=50` für das eigene Programm `Code/mcmule_oversample/mcmule_oversample` (Faktor auf prob_R, danach normiert).

**Welcher Output, und wie unterscheidet man „echt“ von „übersampelt“?**
- **N (gewichtet):** viele Photon-Events, jedes leicht. Histogramm **mit Gewichten** gefüllt → physikalische (echte) Verteilung, mit kleinen Fehlern. **Nur Events gezählt** (ohne Gewicht) → übersampelte, unphysikalische Verteilung (50× zu viele Photonen). Ein gemeinsames Sample mit vielen Photonen *und* richtigen Verhältnissen geht also, aber nur gewichtet.
- **CU (ungewichtet, Gewichte ±1):** Zählen = physikalisch. Photonanteil = Natur, also wenige Photonen. Das ist die Form, die TGEANT braucht (TGEANT liest kein Gewicht).

## ξ_c = 1 oder 0.1 (oder kleiner)? – einfach erklärt (03.12.)

**Was ξ_c tut:** Das R-Piece hat bei weichen Photonen (ξ → 0) eine Divergenz ~1/ξ. FKS zieht deshalb für alle Photonen mit **ξ < ξ_c** ein Gegen-Event ab (das Photon „weich gemacht“, ohne Photon, negatives Gewicht). Genau diesen abgezogenen Teil addiert NLO0 analytisch integriert wieder dazu (für 0 < ξ < ξ_c, `xieik`). Photonen mit **ξ > ξ_c** sind in R ganz normale Events mit positivem Gewicht und **ohne Gegen-Event**.

**Gleiche Grenze, zwei Rollen:** ξ_c ist in NLO0 und R derselbe Wert. In NLO0 ist es die *obere* Grenze des zurückaddierten weichen Bereichs (0…ξ_c). R deckt den ganzen Bereich 0…ξ_max ab, zieht aber nur *unterhalb* von ξ_c das Gegen-Event ab. Darüber ist R reine reelle Abstrahlung. Kurz: Unterhalb von ξ_c teilen sich NLO0 und R die Arbeit (abziehen + zurückaddieren), oberhalb macht R alles allein.

**Übersetzung ins Labor:** Für Photonen in Vorwärtsrichtung (das sind fast alle) gilt bei 100 GeV: **ξ ≈ E_γ(lab) / 100 GeV** (√s = 13.73 GeV, Boost γ = 7.35). Damit:

| xinormcut | Photonen mit Gegen-Event (abgezogen) | Photonen ohne Gegen-Event |
|---|---|---|
| 1 (jetzt) | alle bis ~100 GeV | keine |
| 0.1 | unter ~10 GeV | über ~10 GeV |
| 0.01 | unter ~1 GeV | über ~1 GeV |
| 0.001 | unter ~100 MeV | **über ~100 MeV** |

**Bild:** ξ_c ist eine Linie im Photonspektrum. Unterhalb der Linie wird jedes Photon-Event mit einem negativen Zwilling ohne Photon „verrechnet“. Oberhalb steht das Photon für sich allein. Das Endergebnis ist gleich, egal wo die Linie liegt (ξ_c-Test 0.1 vs. 1: 0.9 σ). Wo die Linie liegt, entscheidet aber, wie viele Photonen einen negativen Zwilling haben.

**Bedeutung fürs Photonproblem:** Bei ξ_c = 1 und auch bei 0.1 haben unsere 200-MeV-Photonen (ξ ≈ 0.002) einen negativen Zwilling. Genau diese Paare werden im Cell Resampling vermischt, und das Photon verliert Gewicht. Bei **xinormcut = 0.001** lägen Photonen über ~100 MeV oberhalb der Linie: kein Zwilling, positives Gewicht, nichts zu vermischen. Außerdem wird σ_R netto größer → R bekommt in der Generierung automatisch mehr Punkte.
- **Vorschlag (Claude):** xinormcut = 0.001 testen, eventuell zusätzlich 0.01. Das braucht keine Codeänderung, nur eine neue Integration NLO0 + R.
- **Zu prüfen:** NLO0 + R gleich wie bei ξ_c = 1 (wie beim 0.1-Test), χ² der Integration ok. Danach Eventgenerierung: Kommen die Photonen über 100 MeV vollständig an?
- **Risiko:** Bei kleinem ξ_c werden die einzelnen Beiträge größer (NLO0 bekommt einen größeren log ξ_c-Term, R wird größer) → mögliche numerische Probleme. Bei uns ist R aber winzig gegen NLO0 (0.69 µb pro Dekade gegen 26 mb), daher vermutlich unkritisch.

## Vorschlag: Photon in `EVENT_DISTANCE` (03.12.)

`EVENT_DISTANCE` steht **im Userfile** (z. B. `userfile_beamspread.f95`, Zeile ~203), nicht in McMule. Eine Änderung ist also eine Userfile-Änderung, kein Neubau von McMule. Jetzt:

  d = √[ (ΔE_μ / 5 MeV)² + (Δθ_μ / 15 µrad)² ],   Zelle erlaubt bis d < dmax = 1

Vorschlag: einen Photon-Term dazu, mit dem Photon-Impuls im Labor (Events ohne Photon haben Photon-Vektor 0):

  d = √[ (ΔE_μ / 5 MeV)² + (Δθ_μ / 15 µrad)² + (|Δk⃗_γ| / k_thr)² ]

- k_thr legt fest, ab welcher Photonenergie Events mit und ohne Photon nicht mehr gemischt werden. Vorschlag **k_thr ≈ 10 MeV**: Ein 200-MeV-Photon-Event ist dann d ≈ 20 von jedem Event ohne Photon entfernt → nie in derselben Zelle. Ein 1-MeV-Photon (unmessbar) darf noch mit seinem Gegen-Event verrechnet werden. Über |Δk⃗| zählt auch die Richtung (wichtig für die ECAL2-Position).
- **Mit Beamspread** zusätzlich die Strahlenergie: (ΔE_beam / 5 MeV)² oder besser den Energieverlust (Δ(E_beam − E_μ) / 5 MeV)² statt ΔE_μ (Frage an Marco).
- **Preis:** Zellen finden schwerer Nachbarn → mehr Zellen „zu groß“ → mehr negative Events bleiben übrig. Das Gegen-Event (−) findet aber weiter genug Nachbarn ohne Photon (NLO0-Events, sehr viele), daher vermutlich verkraftbar. Testen: Anteil negativer Events + Photonspektrum in CU.

## Was bringt Übersampeln wirklich? (03.12.)

- **Gewichtete Verteilung = physikalisch:** Ein mit Gewichten gefülltes Histogramm *ist* dσ/dx, genauso wie die Histogramme aus der Integration. Unphysikalisch ist nur das bloße Zählen von Events. Man kann daraus also Physik ablesen (Photonspektrum, ECAL2-Trefferbild, E_γ gegen θ_μ, …), mit viel kleineren Fehlern, für beliebige Observablen nach dem Erzeugen.
- **Was es nicht kann:** TGEANT liest kein Gewicht. Für die Detektorsimulation braucht man ungewichtete Events (CU), und dort ist der Photonanteil immer der natürliche.
- **Nutzen für die Arbeit:**
  1. **Diagnose:** Der Test zeigt, ob der Photonverlust in CU an zu wenigen R-Punkten liegt (dann hilft Übersampeln auch in CU) oder am Cell Resampling (dann `EVENT_DISTANCE` / kleines ξ_c).
  2. Falls CU damit näher an 100 % kommt: realistisches CU-Sample für TGEANT ohne zusätzliche Rechenzeit.
  3. Gewichtete Photonstudien auf Generator-Ebene mit hoher Statistik.
- **Ehrlich:** Wenn das Ziel nur ein realistisches CU-Sample ist, ist ein kleines ξ_c (keine Codeänderung) vermutlich der direktere Weg. Übersampeln ist dann vor allem ein Diagnose-Werkzeug.

## Warum VEGAS weiche Photonen kaum sampelt (03.12.)

- VEGAS verteilt die Punkte im R-Piece nach dem Betrag des **subtrahierten** Integranden, also (Photon-Event − Gegen-Event). Unterhalb von ξ_c ist das (f(ξ) − f(0))/ξ, und das bleibt für ξ → 0 endlich.
- Pro Dekade in ξ (bzw. E_γ) wird dieser Integrand daher ∝ ξ kleiner → **pro Dekade nach unten ~10× weniger Punkte**.
- Das physikalische Photonspektrum (nur die Photon-Events) ist aber **flach pro Dekade** (0.69 µb). Die wenigen Punkte im weichen Bereich tragen deshalb riesige Gewichte (pro Dekade ~10× größer).
- **Folge:** Die Photonzahl ist im Mittel richtig, wird aber von seltenen Events mit riesigem Gewicht dominiert. In einem typischen Sample fehlen sie, unter ~10 MeV kommen gar keine vor. Das passt zu N: 0.1–1 GeV „140 ± 70 %“ aus ~40 Events, unter 10 MeV keine.
- **Abhilfe:**
  - mehr R-Punkte (Übersampeln, Test läuft), oder
  - ξ_c kleiner: Oberhalb von ξ_c wird das unsubtrahierte f(ξ)/ξ gesampelt, also gleich viele Punkte pro Dekade und moderate Gewichte. Mit xinormcut = 0.001 betrifft das alle Photonen über ~100 MeV (ξ ≈ E_γ(lab)/100 GeV in Vorwärtsrichtung).

## Gezählt oder gewichtet? – Beispiel aus dem Übersampling-Minitest (03.12.)

Minitest (R × 50, 1.7·10⁵ Events, 172 Photon-Events, Photonenergie ins Labor geboostet):

| E_γ(lab) | gezählt (Anteil der Photon-Events) | gewichtet (Anteil) | σ pro Dekade [µb] (gewichtet) | Integration |
|---|---|---|---|---|
| 10–100 MeV | 0 | 0 | 0 | 0.69 |
| 0.1–1 GeV | 7 (4 %) | 26 % | 0.60 | 0.69 |
| 1–10 GeV | 57 (33 %) | 31 % | 0.74 | Höcker |
| 10–100 GeV | 108 (63 %) | 43 % | 1.01 | Höcker |

- **Gewichtet = physikalisch, auch in den absoluten Zahlen** (σ pro Bin, Zählrate = σ × Luminosität). Schon mit 7 Events stimmt 0.1–1 GeV grob mit der Integration überein.
- **Gezählt = nur die Sampling-Dichte von VEGAS:** Die Form ist ganz anders (0.1–1 GeV: 4 % statt 26 %). Die Verteilung ändert sich also stark, wenn man die Gewichte berücksichtigt. Physikalisch ist nur die gewichtete.
- **Übersampeln skaliert die Zahl der R-Punkte überall gleich**, ändert aber nicht, *wo* VEGAS sampelt. Pro Dekade nach unten kommen weiterhin ~10× weniger Punkte, im Minitest gab es kein Photon unter 100 MeV. Ein kleineres ξ_c ändert dagegen die Sampling-Form (oberhalb ξ_c gleich viele Punkte pro Dekade).

## Ergebnis Übersampling-Test: Photonen in CU wiederhergestellt (03.12.)

Job 4879946 (NCU, nenter 5000, itmx 20, R × 50 über `Code/mcmule_oversample`, Integration `evtgen_24_11_NLO0corrected`, ohne Beamspread). Photonen im CU-LHE gezählt und mit der Erwartung aus der Integration (0.69 µb pro Dekade / 26.2 mb) verglichen:

| E_γ(lab) | CU ohne Übersampeln (1.27 M Events) | CU mit R × 50 (1.47 M Events) |
|---|---|---|
| 1–10 MeV | 0 von ~33 (0 %) | 10 von ~39 (26 %) |
| 10–100 MeV | 5 von ~33 (15 %) | 27 von ~39 (70 %) |
| 100–300 MeV | 3 von ~16 (19 %) | 24 von ~18 (130 ± 27 %) |
| Photon-Events gesamt | 84 | 172 |

- Mit 50× mehr R-Punkten kommen die Photonen ab ~100 MeV im fertigen, ungewichteten CU-Sample in der physikalisch erwarteten Zahl an. Der Photonverlust ohne Beamspread war also ein **Sampling-Problem** (zu wenige R-Punkte, die Dichte fällt pro Dekade), nicht das Cell Resampling.
- Unter 100 MeV fehlen weiterhin Photonen, weil die Sampling-Dichte pro Dekade nach unten weiter fällt (Übersampeln ändert die Form nicht). → Test mit ξ_c = 0.001 läuft (Job 4879947).
- Kosten: Laufzeit wie vorher (CU-Stufe ~1 h). Negative Events: 2 von 1.47 M. Im Resampling werden ~3,500 statt ~70 negative Events pro Iteration behandelt, 0 Zellen zu groß.

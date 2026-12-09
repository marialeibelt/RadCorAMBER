# Erkenntnisse KW50 (07.12.–13.12.2026) – McMule-Strahlungskorrekturen AMBER

Vorwoche: `Erkenntnisse/2026-KW49_Erkenntnisse.md` · Aktuelle Liste: `meetings/2026-KW49-50_ToDo.md`

## Photon-Cut-Scan: 1/k-Spektrum bis 0.1 keV bestätigt (Läufe vom 03.12.)

R-only-Integrationen mit E_γ(lab) > Cut, ξ_c = 1, Statistik 10000,25,40000,50, alle χ² 0.91–1.13:

| Cut E_γ > | 10 MeV | 1 MeV | 0.1 MeV | 10 keV | 1 keV | 0.1 keV |
|---|---|---|---|---|---|---|
| σ_R [µb] | 3.3295(20) | 4.0227(21) | 4.7130(22) | 5.4133(25) | 6.1020(24) | 6.7886(24) |
| Zuwachs zur nächsten Dekade [µb] | | 0.693 | 0.690 | 0.700 | 0.689 | 0.687 |

- **Pro Dekade im Cut kommen konstant 0.69 µb dazu**, von 10 MeV bis 0.1 keV, genau wie vorhergesagt. Das Photonspektrum ist also über 5 Dekaden exakt ~1/k (flach in log E_γ). Die Integration beschreibt weiche Photonen richtig, ohne Abschneiden.
- Relativ zum Gesamt-Wirkungsquerschnitt (26.2 mb): 2.6·10⁻⁵ pro Dekade. Photonen werden bei kleinerem Cut häufiger, aber nur logarithmisch.
- **Fit** σ_R(Cut) = a − b · log10(Cut/MeV): **b = 0.6924 ± 0.0005 µb pro Dekade** (χ²/ndf = 2.4; der Schritt 10 keV → 0.1 MeV ist mit 0.700 etwas höher, sonst 0.687–0.693).
- **Plots** (`Code/plot_photon_cut_scan.py`, `McMule_Results/Figures/07_12_photon_cut_scan/`):
  - `07_12_photon_cut_scan_logEph.png`: dσ/dlog10(E_γ) für alle Cuts. Oberhalb ihres Cuts liegen alle Läufe exakt aufeinander (Verhältnis zum 0.1-keV-Lauf = 1 ± wenige %), darunter null. Plateau 0.69 µb von 0.1 keV bis ~300 MeV, dann der ISR-Höcker (Maximum ~1.27 µb bei ~7 GeV) und der Abfall bei ~100 GeV.
  - **Der Lauf ohne Cut ist im weichen Bereich stark verrauscht** (Spitzen bis 17 µb, darunter viele leere Bins), die Läufe mit Cut sind glatt. Grund: Ohne Cut sampelt VEGAS den *subtrahierten* Integranden (Photon-Event − Gegen-Event), der bei kleinem E_γ verschwindet → wenige Punkte mit riesigen Gewichten. Mit Cut gibt es keine Gegen-Events mehr, VEGAS sampelt das echte 1/k-Spektrum → glatt. Das ist derselbe Effekt, der in der Eventgenerierung die weichen Photonen verschwinden lässt (KW49 „Warum VEGAS weiche Photonen kaum sampelt“), hier direkt sichtbar.
  - `07_12_photon_cut_scan_sigma.png`: σ_R(E_γ > Cut) gegen log10(Cut) mit Geradenfit.

## ξ_c = 0.001: Ergebnis unabhängig von ξ_c bestätigt (Lauf vom 03.12.)

NLO0 + R, gleiche Statistik und Kinematik (0.0316–4 mrad, ohne Beamspread), χ² NLO0 0.91, R 1.00:

| xinormcut | NLO0 [µb] | R [µb] | NLO0 + R [µb] |
|---|---|---|---|
| 1 | 26206.70110(43) | 0.56094(128) | 26207.26203(135) |
| 0.1 | 26206.00923(49) | 1.25453(129) | 26207.26376(138) |
| 0.001 | 26204.62458(42) | 2.63950(121) | **26207.26407(128)** |

- Differenz zu ξ_c = 1: 0.0020 ± 0.0019 µb (1.1 σ, relativ 8·10⁻⁸) → **physikalisches Ergebnis unabhängig von ξ_c**, auch bei 0.001.
- R wächst pro Dekade in ξ_c um 0.69 µb (1 → 0.1: +0.69; 0.1 → 0.001: +1.385 = 2 × 0.69), NLO0 sinkt um genau so viel. Das ist dieselbe Zahl wie die Photonrate pro Dekade: Was unterhalb ξ_c nicht mehr als Photon-Event in R steckt, steckt integriert in NLO0.
- R netto ist bei ξ_c = 0.001 ~4.7× größer als bei ξ_c = 1 → in der Eventgenerierung bekommt R automatisch ~4.7× mehr Punkte (Anteil ~1·10⁻⁴ statt 2·10⁻⁵).
- Ordner: `/nfs/momos/user/mleibelt/evtgen_03_12_xi0001_NLO0R` (Seeds NLO0 51544, R 88867).

## Warum erwartet man ein 1/k-Spektrum (flach in log E_γ)? (07.12.)

**Kurz:** Ein weiches Photon „sieht“ vom Streuprozess nur, dass sich der Impuls des geladenen Teilchens plötzlich ändert. Dafür ist die abgestrahlte *Energie* pro Frequenzintervall bei kleinen Frequenzen konstant. Die *Zahl* der Photonen ist Energie / (Energie pro Photon) und geht deshalb wie 1/k.

**Klassisch (Bremsstrahlung):** Die Ladung ändert ihre Geschwindigkeit fast schlagartig (die Streuung dauert viel kürzer als 1/ω für weiche Photonen). Die Fourier-Transformierte eines Sprungs ist ~1/ω, also ist das Strahlungsfeld ~1/ω, und die abgestrahlte Energie pro Frequenz dI/dω ~ ω² · |Feld|² = konstant. Photonzahl: dN/dω = (1/ħω) · dI/dω ∝ 1/ω.

**Quantenfeldtheoretisch (Eikonal-/Soft-Näherung):** Für k → 0 faktorisiert das Matrixelement mit Photon:
  |M(… + γ)|² ≈ e² · S(k) · |M_Born|²,  S(k) = − Σ_ij η_i η_j (p_i·p_j) / ((p_i·k)(p_j·k))
- Jedes (p·k) ist proportional zu E_γ → S(k) ∝ 1/E_γ².
- Der Phasenraum des Photons ist d³k / (2E_γ) ∝ E_γ dE_γ dΩ.
- Zusammen: dσ ∝ (1/E_γ²) · E_γ dE_γ = **dE_γ / E_γ = d(ln E_γ)** → gleich viel Wirkungsquerschnitt pro Dekade.

**Folgen:**
- Integriert man bis E_γ → 0, divergiert σ_R logarithmisch (IR-Divergenz). Bei NLO hebt sich das gegen die virtuelle Korrektur weg (FKS: Gegen-Event in R, zurückaddierter Teil in NLO0). Physikalisch würde die Photonzahl bei extrem kleinen Energien resummiert (Exponentiation). Bei uns sind die Raten aber winzig.
- **Warum so klein (2.6·10⁻⁵ pro Dekade)?** Der Vorfaktor ∫S dΩ hängt davon ab, wie stark sich die Ladung umlenkt. Bei Q² ≪ m_μ² (unser Bereich: Median Q² ≈ 2·10⁻⁵ GeV², m_μ² = 0.011 GeV²) ändert das Myon seine Richtung kaum → fast keine Abstrahlung. Für Q² → 0 verschwindet sie ganz. Das Proton ist schwer und strahlt noch weniger.
- Das 1/k-Gesetz gilt nur für **weiche** Photonen. Bei harten Photonen (GeV-Bereich bis zur kinematischen Grenze ~100 GeV) bricht die Eikonal-Näherung zusammen → Höcker bei ~3–30 GeV (ISR) und Abfall am Rand.
- **Bestätigt** im Photon-Cut-Scan: 0.69 µb pro Dekade von 0.1 keV bis ~300 MeV, und im log-E_γ-Spektrum der Integration (Plateau).

## ξ_c-Vergleich: Verteilungen (07.12.)

Skript `Code/plot_xic_comparison.py`, Plots `McMule_Results/Figures/07_12_xic_comparison/` (pro Observable: NLO0 + R für ξ_c = 1 / 0.1 / 0.001, Verhältnis zu ξ_c = 1, und die Pieces einzeln), Werte `McMule_Results/Vals/07_12_xic_comparison/07_12_xic_comparison.txt`.

| Observable | χ²/ndf ξ_c = 0.1 vs 1 | χ²/ndf ξ_c = 0.001 vs 1 | ndf |
|---|---|---|---|
| θ_μ (th3) | 0.91 | 0.98 | 500 |
| Q² | 0.94 | 0.98 | 500 |
| E_μ | 1.00 | 1.01 | 496 |
| E_γ | 1.02 | 1.00 | 495 |
| θ_γ (th5) | 1.02 | 1.21 | 251 |
| φ_γ (phi5) | 1.03 | 1.24 | 500 |

- Alle Myon-Verteilungen und E_γ: NLO0 + R gleich, unabhängig von ξ_c. Die Pieces verschieben sich stark (z. B. bei kleinem θ_μ: R(0.001) ≈ 4× R(1), NLO0 entsprechend kleiner), die Summe nicht.
- **Was der Summary-Plot (`07_12_xic_summary.png`) zeigt:**
  - *Links:* Integrierter Wirkungsquerschnitt NLO0 + R relativ zu ξ_c = 1 (Punkte, linke Achse; Abweichungen ≤ 0.002 µb bei 26207 µb, im Rahmen der Fehler) und gleichzeitig die Verschiebung der Pieces (gestrichelt, rechte Achse): R wächst um +0.69 / +2.08 µb, NLO0 sinkt um genau so viel. → Die Pieces verschieben sich um das ~1000-Fache dessen, was sich die Summe ändert.
  - *Rechts:* Für jede Verteilung das χ²/ndf der Bin-für-Bin-Differenz zwischen ξ_c = 0.1 bzw. 0.001 und ξ_c = 1. ≈ 1 heißt: die Verteilungen sind innerhalb der statistischen Fehler gleich.
- θ_γ und φ_γ bei 0.001 leicht erhöht (1.2, statistisch ~2–4 σ über 1). Vermutlich unterschätzte Fehler im ξ_c = 1-Lauf: Dort tragen Photon-Events mit kleinem ξ seltene, sehr große Gewichte (siehe KW49 „Warum VEGAS weiche Photonen kaum sampelt“). Keine Auswirkung auf σ oder Myon-Observablen.

## Wo fehlt der Anteil, den R pro Dekade dazugewinnt? (07.12., Frage Maria)

- Mit einem Photon-Cut ε (Labor) teilt sich σ_NLO in σ(Photon über ε) = R(E_γ > ε) und σ(kein Photon über ε) = σ_NLO − R(E_γ > ε). Die Summe ist fest. Wird ε eine Dekade kleiner, wächst der erste Teil um 0.69 µb, und der zweite verliert genau 0.69 µb. Beispiel ε = 1 MeV: σ(kein Photon > 1 MeV) = 26207.262 − 4.023 = 26203.239 µb.
- In NLO0 kann man keinen Photon-Cut setzen: NLO0-Events haben kein Photon, das weiche Photon ist dort nur analytisch integriert enthalten.
- **Die „obere Grenze“ von NLO0 ist ξ_c:** Das integrierte weiche Photon in NLO0 geht von 0 bis ξ_c. NLO0 verliert pro Dekade in ξ_c genau 0.69 µb (26206.701 → 26206.009 → 26204.625 µb für ξ_c = 1 / 0.1 / 0.001). Das ist dieselbe Zahl wie beim Photon-Cut. NLO0(ξ_c) ist also ungefähr „σ ohne Photon über ξ_c“.
- **Unterschiede zu einem echten Photon-Cut:**
  - ξ_c schneidet auf die Photonenergie im Schwerpunktsystem (ξ = 2E*/√s). Im Labor entspricht das nur für Photonen in Vorwärtsrichtung E_γ ≈ ξ · 100 GeV.
  - NLO0 benutzt die Soft-(Eikonal-)Näherung. Die Abweichung davon steckt in R unterhalb von ξ_c (Photon-Event minus Gegen-Event).
- **Den exakten Wert „kein Photon über ε“** bekommt man ohne neuen Lauf als σ_NLO − R(E_γ > ε). Zur Kontrolle ginge auch NLO0 + R mit umgekehrtem Cut (E_γ < ε): Die Gegen-Events haben E_γ = 0 und bleiben dabei drin.

## Cross-Check: dieselben 0.69 µb pro Dekade an drei Stellen (07.12.)

Plot `McMule_Results/Figures/07_12_soft_photon_crosscheck/07_12_soft_photon_crosscheck.png` (Skript `Code/plot_soft_photon_crosscheck.py`). x-Achse: Anzahl Dekaden unter der Referenz (Photon-Cut ε = 10 MeV bzw. ξ_c = 1), y-Achse: Änderung des Wirkungsquerschnitts.

| Größe | Steigung [µb pro Dekade] |
|---|---|
| R(E_γ^lab > ε), Photon-Cut-Scan | +0.6925 ± 0.0006 |
| R(ξ_c) | +0.6928 ± 0.0007 |
| NLO0(ξ_c) | −0.6922 ± 0.0002 |
| NLO0 + R (ξ_c) | +0.0007 ± 0.0008 |

Ob man über die Photonenergie im Labor schneidet oder die FKS-Grenze ξ_c verschiebt: Pro Dekade wandern 0.69 µb zwischen „Photon“ und „kein Photon“, und die Summe bleibt konstant. Damit ist die Beschreibung des weichen Photons in der Integration in sich konsistent. Das ist das 1/k-Verhalten (siehe „Warum erwartet man ein 1/k-Spektrum“): Jede Dekade in E_γ (bzw. ξ) trägt denselben Wirkungsquerschnitt.

**Achse im Cross-Check-Plot:** Die x-Achse zählt nur Dekaden (dimensionslos) unter der jeweiligen Referenz: ε = 10 MeV beim Photon-Cut, ξ_c = 1 bei FKS. Gleiches x heißt *nicht* gleiche Energie. ξ = 2E*_γ/√s ist dimensionslos (CMS-Energie). Für Photonen in Vorwärtsrichtung gilt E_γ(lab) ≈ ξ · 100 GeV, also ξ_c = 0.1 ≈ 10 GeV (nicht 0.1 MeV). Die Werte stehen im Plot an den Achsenmarken.

## Eventgenerierung: ξ_c = 0.001 vs. Übersampeln vs. Standard (07.12.)

Je 1 CU-Job (nenter 5000, itmx 20, ohne Beamspread). Photon-Events pro Dekade E_γ(lab), Erwartung aus dem glatten 0.1-keV-R-Lauf (0.693 / 0.692 / 0.720 / 1.094 / 0.821 µb pro Dekade, geteilt durch σ_NLO):

| E_γ(lab) | ξ_c = 1 (alt) | ξ_c = 1, R × 50 | ξ_c = 0.001 (Standard-McMule) |
|---|---|---|---|
| 1–10 MeV | 0 % | 26 % | 5 % |
| 10–100 MeV | 15 % | 70 % | 60 % |
| 0.1–1 GeV | 29 % | 134 % | 66 % |
| 1–10 GeV | 79 % | 80 % | 76 % |
| 10–100 GeV | 68 % | 69 % | 58 % |
| Events / Photon-Events | 1.27 M / 84 | 1.47 M / 172 | 1.38 M / 118 |

- **ξ_c = 0.001** verbessert 10 MeV–1 GeV deutlich (15–29 % → 60–66 %), aber weniger als R × 50. Resampling betrifft nur noch ~4 negative Events pro Iteration (ξ_c = 1: ~70).
- **Neu: Auch harte Photonen (1–100 GeV) fehlen in allen drei CU-Samples** (zusammen 1–10 GeV: 135 von ~172 = 78 %, 10–100 GeV: 84 von ~129 = 65 %, also ~3–5 σ zu wenig). Im gewichteten N-Sample stimmen sie dagegen (98 % bzw. 103 %).
  - Das Unweighting ist laut Code unverzerrt (`UNWEIGHT` in `mctools.f95`: Wahrscheinlichkeit |w|/w_max, w_max = größtes Gewicht der Iteration), und die CU-Gewichte sind innerhalb eines Samples bis auf 0.1 % gleich.
  - Cell Resampling berührt bei ξ_c = 0.001 nur ~4 Zellen pro Iteration und kann das kaum erklären.
  - Ursache noch **unklar**. Nächster Diagnose-Schritt: ein CU-Job mit dem Generator-Flag `T` (speichert die Events vor dem Resampling und vor dem Unweighting) → dann sieht man bei *derselben* Sampling-Runde, in welchem Schritt die harten Photonen verschwinden.
- **Gewichtetes N-Sample mit R × 50** (geparst, 87 M Events, 89,822 Photon-Events): σ pro Dekade 10–100 MeV 0.687 µb (erwartet 0.692), 1–10 GeV 1.076 (1.094), 10–100 GeV 0.849 (0.821) → passt. Bei 0.1–1 GeV 1.051 statt 0.720, aber **ein einziges Event trägt 34 % dieser Dekade** (ohne es: 0.696 µb). Auch mit 50× Übersampeln dominieren im weichen Bereich seltene Riesengewichte. 97.7 % der Photonen treffen ECAL2.

## Begriffe einfach erklärt: Jacobi-Faktor, `xjac`, Photon-Defizit in CU, Beamspread in `EVENT_DISTANCE` (07.12.)

- **`xjac` ist McMule** (`vegas_m.f95`, `PREPARE_VEGAS`): beim Integrieren `xjac = 1/calls`, beim Erzeugen von Events `xjac = 1/prob`. Das Übersampling-Testprogramm verändert nur `prob`.
- **Jacobi-Faktor:** VEGAS würfelt gleichmäßig in [0,1]ⁿ und übersetzt das über ein verzerrtes Gitter in Phasenraumpunkte: viele Punkte, wo der Integrand groß ist, wenige, wo er klein ist. Jeder Punkt trägt deshalb mit, wie viel Phasenraum er vertritt (= Jacobi-Faktor): klein in dicht besetzten Gegenden, groß in dünn besetzten. Gewicht = f(x) × Jacobi. Bild: Bei einer Umfrage zählt eine Person aus einer kaum befragten Gegend in der Hochrechnung entsprechend mehr. `xjac = 1/prob` ist dasselbe eine Ebene höher: Bekommt ein Piece nur den Anteil prob der Punkte, vertritt jeder Punkt 1/prob-mal so viel.
- **„CU liefert nur 30–50 % der erwarteten Photonen“:** Aus der Integration ist der physikalische Anteil von Events mit einem Photon in einem Energiebereich bekannt (100–300 MeV: 0.33 µb / 26.2 mb ≈ 1.3·10⁻⁵ ≈ 1 von 80,000). Ein ungewichtetes Sample mit N Events müsste daher N × 1.3·10⁻⁵ solche Photonen enthalten (bei 2.8 M: ~35). Gefunden: 16 → das Sample enthält weniger Photonen, als die Physik vorhersagt.
- **Beamspread und `EVENT_DISTANCE`:** Ein Event ohne Photon mit 99.8 GeV Strahl hat ein Myon mit ≈ 99.8 GeV. Ein Event mit 100.0 GeV Strahl und 0.2-GeV-Photon hat ebenfalls ein Myon mit ≈ 99.8 GeV. Für eine Distanz, die nur E_μ und θ_μ kennt, sind das Nachbarn: Ein tieferer Strahl sieht aus wie Energieverlust durch ein Photon. Ohne Beamspread (immer 100 GeV) sind beide sauber getrennt. Abhilfe: Energieverlust E_beam − E_μ statt E_μ in die Distanz (A: 0, B: 0.2 GeV → wieder getrennt).

## Photon-Cut nur in R für die Produktion? (07.12.)

- Ein Cut E_γ > ε nur im R-Piece entfernt dort die Photonen unter ε **und** alle FKS-Gegen-Events (E_γ = 0). NLO0 enthält das weiche Photon bis ξ_c aber schon analytisch → Doppelzählung:
  NLO0 + R(E_γ > ε) = σ_NLO + [R(E_γ > ε) − R(ξ_c)] ≈ σ_NLO + 0.69 µb × (Dekaden zwischen ε und ξ_c · 100 GeV).
- Zahlen: ξ_c = 1, ε = 1 MeV → +4.023 − 0.561 = **+3.46 µb** (= 5 × 0.69). Die Summe hängt dann vom Cut ab → unphysikalisch.
- Nur wenn ε ≈ ξ_c · 100 GeV gewählt wird (z. B. ξ_c = 0.001, ε ≈ 100 MeV), hebt sich das fast auf. Das ist aber Slicing (Marco: nicht der Weg) und nicht exakt, weil ξ_c im Schwerpunktsystem und ε im Labor schneidet (die Umrechnung hängt vom Photonwinkel ab). Der Restfehler wäre mit einem R-only-Lauf (ξ_c = 0.001, E_γ > 100 MeV) direkt messbar: R_cut − R(ξ_c = 0.001).
- Empfehlung (Maria/Claude): **kein Photon-Cut im Hauptsample**, aber ein **eigenes Photon-Sample mit Cut** (nur R, getrennt normiert) für Photon-Studien. ξ_c = 0.001 macht das Spektrum nur oberhalb von ~100 MeV glatt, darunter bleibt es verrauscht (Plot `07_12_xic_photon_noise`).

## Negative Events: positive behalten, negative als eigenes Sample durch TGEANT und abziehen – ausführlich (07.12.)

1. **Was ein negatives Event ist:** Nach CU haben fast alle Events Gewicht +1, wenige −1 (18.3 M ohne Beamspread: 25; 2.8 M mit Beamspread: 72). Ein −1-Event heißt: „An dieser Stelle im Phasenraum ist ein Event zu viel – abziehen.“ Es ist ein NLO-Korrekturterm, den das Cell Resampling nicht mit Nachbarn verrechnen konnte. Richtige Zählrate im Bin = (Anzahl positive) − (Anzahl negative).
2. **Heute:** `lhe_to_root` verwirft die negativen Events → Zählrate zu hoch. Global vernachlässigbar, aber die negativen liegen alle bei großem Q² (dort bis 0.5–1 % der Events pro Bin) → diese Bins um diesen Anteil zu hoch; bei 700 M Events ~5 σ.
3. **Warum nicht einfach mit Gewicht −1 durch TGEANT:** TGEANT liest nur Vertex und Vierervektoren (`T4ROOTFileEvent.cc`), kein Gewicht, und simuliert jedes Event normal. Im TGEANT-Output steht kein Gewicht mehr. Die Zuordnung über die Reihenfolge ist unsicher (20 Events gingen durch Geant4-Warnungen verloren → Verschiebung).
4. **Lösung:** Datei A = alle positiven Events, Datei B = nur die negativen (als normale Events gespeichert). Beide getrennt durch TGEANT (und Coral/Phast). In der Analyse: **Histogramm(A) − Histogramm(B)**. Die Herkunft kennt man über die Datei, dafür braucht TGEANT kein Gewicht. Bild: Kassenbuch mit eigener Rückgabeliste, am Ende Einkäufe − Rückgaben.
5. **Warum nach TGEANT abziehen:** Akzeptanz, Auflösung und Rekonstruktion wirken auf negative Events genauso wie auf positive. Nach der Detektorsimulation abzuziehen ist konsistent, vorher würden die Detektoreffekte für diesen Teil fehlen.
6. **Kosten:** 700 M Events mit Beamspread → ~18,000 negative Events → ~18 zusätzliche TGEANT-Batches (gegenüber ~700,000).
7. **Unabhängig davon „positive alle behalten“:** Das zweite Unweighting in `lhe_to_root` wirft 0.07–0.55 % der positiven Events zufällig weg, nur weil die Gewichte der 20 Iterationen um ≤ 1 % schwanken. Alle Iterationen sampeln dieselbe Physik → alle positiven Events mit Gewicht 1 behalten: keine Verzerrung, kein Verlust.

## Pile-up-Einstellungen in TGEANT erklärt (07.12.)

**Pile-up:** Der Strahl liefert 2·10⁶ Myonen/s (alle ~500 ns eins). Während das Streu-Event (t = 0) gemessen wird, fliegen andere Strahlmyonen durch und erzeugen Signale. TGEANT mischt dafür zusätzliche Myonen aus der Strahldatei mit zufälligen Zeiten dazu.

| Einstellung (`settings_Mary_root.xml`, `alignment_prm.xml`) | Wert | Bedeutung |
|---|---|---|
| `usePileUp` | true | Pile-up an |
| `beamFile` | `output_compass_mu100.dat` | Quelle der Pile-up-Myonen (Position, Richtung, Impuls aus der Strahloptik-Simulation) |
| `beamFileType` | Both | Strahl- und Halo-Myonen |
| `beamFlux` | 0.002 /ns | 2 MHz |
| `timeGate` | 104280 ns | Pile-up-Zeiten in ±104 µs → 0.002 × 208,560 ≈ 417 Myonen pro Event |
| `usePileUpAbsorber` (Target) | true | Teilchen mit \|t\| > `pileUpAbsorberHalfTimeGate` werden beim Durchqueren des Target-Volumens gestoppt (`fStopAndKill`) |
| `pileUpAbsorberHalfTimeGate` | 1000 ns | → nur Pile-up mit \|t\| < 1 µs erreicht die Detektoren hinter dem Target |
| `saveHitsOutsideTimeWindow` | false | Hits außerhalb des Fensters werden nicht gespeichert (kleinere Dateien) |
| `timeWindowToSaveHits` | 1000 ns | Fenster für gespeicherte Hits |
| TPC `generateEvents`, `generatePadResponse` | true | volle TPC-Signalsimulation (Ionisation, Drift, Pad-Antwort) – teuer |

- **Warum 104 µs:** Das ist die Driftzeit der TPC. Alles, was in dieser Zeit durch die TPC fliegt, landet im selben TPC-Bild.
- **Warum trotzdem schnell (16 min/Batch):** Die ~417 Myonen erzeugen in der TPC realistische Spuren. Danach stoppt der Absorber alle außer den ~4 im ±1-µs-Fenster. ECAL2 und die anderen schnellen Detektoren sehen nur diese. Also: langes Fenster für die TPC, kurzes für den Rest.
- **Martins Empfehlung** (Absorber aus, alle Hits speichern, alles über `timeGate`): realistischer, aber alle Myonen im Fenster laufen durch den ganzen Detektor. Mit 104 µs sind das ~417 pro Event (~6 h/Batch). Das geht nur mit kleinem timeGate, und dann fehlt der TPC ihr Fenster.
- **Entscheidung hängt an der TPC-Frage (Jan):** mit TPC → jetziges Setup behalten; ohne TPC → Martins Variante mit ±1 µs und TPC-Simulation aus.

## Wie glatt ist das Photonspektrum? Photon-Cut vs. kleines ξ_c (07.12.)

Mittlerer relativer Bin-Fehler im log-E_γ-Histogramm des R-Pieces, pro Dekade E_γ(lab):

| | 10–100 keV | 0.1–1 MeV | 1–10 MeV | 10–100 MeV | 0.1–1 GeV | 1–10 GeV |
|---|---|---|---|---|---|---|
| R, ξ_c = 1, kein Cut (40 M/It.) | 24 % | 11 % | 11 % | 5.7 % | 1.8 % | 0.9 % |
| R, ξ_c = 0.001, kein Cut (80 M/It.) | 13 % | 7.6 % | 2.1 % | 0.9 % | 0.4 % | 0.5 % |
| R mit Cut 0.1 keV (40 M/It.) | 0.6 % | 0.6 % | 0.5 % | 0.4 % | 0.6 % | 1.0 % |

- Mit Photon-Cut ist das Spektrum überall glatt: keine Gegen-Events, VEGAS sampelt das echte 1/k-Spektrum.
- Ein kleines ξ_c bewirkt dasselbe oberhalb von ξ_c: Bei ξ_c = 0.001 ist das Spektrum ab ~10 MeV ähnlich glatt wie mit Cut (der Lauf hat 2× mehr Punkte pro Iteration, ≈ Faktor 1.4 im Fehler). Darunter rauscht es noch, dort gibt es aber keine messbaren Photonen.
- Fazit: Photon-Cut-Läufe (nur R) eignen sich als saubere Referenz für das Photonspektrum (= σ mit Photon über ε). Für das Event-Sample ist ξ_c = 0.001 die konsistente Wahl (ein Cut nur in R zählt das weiche Photon doppelt).

## Kurtosis der Strahlenergie (07.12.)

Die Kurtosis beschreibt die Form einer Verteilung über die Breite hinaus. Exzess-Kurtosis 0 = Gauß; negativ = oben flacher und kürzere Ausläufer (eher kastenförmig); positiv = spitzer mit langen Ausläufern. Die Strahlenergie aus der 100-GeV-Strahldatei hat −0.41: etwas flacher als Gauß und durch die Strahloptik hart bei ~88–112 GeV begrenzt (die Magnete lassen nur diesen Impulsbereich durch). Der Gauß mit σ/E₀ = 3.8 % hat dieselbe Breite, aber zu lange Ausläufer. Alternative: E_beam direkt aus der Strahldatei ziehen.

**Plot dazu:** `McMule_Results/Figures/07_12_xic_photon_noise/07_12_xic_photon_noise.png` (Skript `Code/plot_xic_photon_noise.py`). Er zeigt dσ/dlog10 E_γ und den relativen Bin-Fehler für R mit ξ_c = 1 und ξ_c = 0.001 sowie den glatten Lauf mit E_γ > 0.1 keV als Referenz (der ξ_c = 0.1-Lauf hat kein log-Histogramm).
- Oberhalb von ~100 MeV (≈ ξ_c · 100 GeV für ξ_c = 0.001) ist ξ_c = 0.001 so glatt wie die Referenz (Bin-Fehler 0.2–0.5 %); bei ξ_c = 1 sind es dort 1–5 %.
- Unterhalb von ξ_c steigt der Fehler bei beiden pro Dekade nach unten etwa um einen Faktor 3 (Sampling-Dichte ∝ ξ, siehe KW49). Bei ξ_c = 0.001 setzt das später ein, deshalb ist es bei gleicher Energie überall rauschärmer (teils auch wegen der 2× Statistik).
- Der Übergang ist nicht scharf bei 100 MeV, weil ξ im Schwerpunktsystem definiert ist: Photonen unter größerem Winkel haben bei gleichem ξ eine kleinere Laborenergie.


## Beamspread-Übersichtsplot (07.12.)

`McMule_Results/Figures/07_12_beamspread_overview/07_12_beamspread_overview.png` (Skript `Code/plot_beamspread_overview.py`):
- **Strahlenergie:** Die McMule-Events (2.8 M, Mittel 99.71 GeV, rms 3.80 GeV) folgen exakt dem Eingabe-Gauß (σ/E₀ = 3.8 %). Die Strahldatei (Strahlmyonen, Mittel 99.98 GeV, rms 3.98 GeV) ist oben etwas flacher und hat steilere Flanken (Kurtosis −0.41), passt aber gut. Der Mittelwert der Events liegt 0.3 GeV tiefer, weil der Wirkungsquerschnitt bei kleinerem s etwas größer ist.
- **Myonenergie:** Ohne Beamspread eine scharfe Linie bei 100 GeV (plus Strahlungsschwanz), mit Beamspread wird sie durch den Strahl auf ±3.8 GeV verbreitert. Den Strahlungsschwanz (Photonen) sieht man dann in E_μ allein nicht mehr → für Photon-Analysen den Energieverlust E_beam − E_μ benutzen.
- **Q²-Form (normiert, mit/ohne):** im ersten Bin (Q² ≈ 10⁻⁵ GeV²) 0.92, sonst ~1.03 konstant. Grund: Der kleinste Winkel ist fest (θ_μ > 0.0316 mrad), damit hängt Q²_min ≈ E²θ²_min von der Strahlenergie ab, und der Beamspread verschmiert die untere Q²-Kante. Weil dort die meisten Events liegen (σ ~ 1/Q⁴), verschiebt die Normierung den Rest um +3 %. Physikalisch also ein Kanteneffekt; für eine Q²-Analyse muss der Beamspread in der Akzeptanz berücksichtigt werden.

## Ursache gefunden: warum in CU Photonen fehlen – Normierung im Unweighting (07.12.)

**Diagnose-Lauf** (Job 4880008, CU mit Generator-Flag `T`, ξ_c = 0.001, nenter 5000, itmx 20, Seed 75472): McMule hat pro Iteration die Events vor dem Resampling (`*.nocres.mme`) und vor dem Unweighting (`*.nounw.mme`) gespeichert (43 GB). Ausgelesen mit `Code/mme_reader/mme_photon_summary.cpp`.

1. **Cell Resampling ist unschuldig:** Die Photon-Gewichte pro Dekade sind vor und nach dem Resampling identisch.
2. **Der Verlust passiert im Unweighting**, aber nicht durch das Würfeln selbst, sondern durch die **Normierung**: In `UNWEIGHT` (`mctools.f95`) bekommt jedes behaltene Event am Ende das Gewicht `wtavgO` = Σw / (Zahl *aller* Events der Iteration). Damit trägt jede Iteration im fertigen Sample proportional zur Zahl ihrer **überlebenden** Events bei, nicht proportional zu ihrem Wirkungsquerschnitt. Die Zahl der Überlebenden pro Iteration schwankt hier zwischen **2,951 und 211,407** (Faktor 70), weil die Obergrenze w_max jeder Iteration von ihrem größten Einzelgewicht bestimmt wird.
3. **Wen das trifft:** Iterationen mit einem seltenen Riesengewicht haben eine kleine Effizienz und werden unterdrückt. Genau dort stecken die seltenen Events mit großem Gewicht, z. B. Photonen. Jedes Event zählt am Ende gleich, statt mit seinem Gewicht.
4. **Quantitativ bestätigt** (Anteil an allen Events):

| E_γ(lab) | korrekt (gewichtet) | erwartet mit McMules Normierung | tatsächlich im CU-Sample |
|---|---|---|---|
| 10–100 MeV | 2.69e-5 | 1.08e-5 (0.40×) | 0.84e-5 ± 29 % |
| 0.1–1 GeV | 2.40e-5 | 2.20e-5 (0.92×) | 2.46e-5 ± 17 % |
| 1–10 GeV | 3.44e-5 | 3.28e-5 (0.95×) | 3.02e-5 ± 15 % |
| 10–100 GeV | 3.88e-5 | 2.25e-5 (0.58×) | 1.75e-5 ± 20 % |

   Die McMule-Normierung sagt die CU-Photonzahlen in allen Dekaden im Rahmen der Fehler voraus → **Ursache bestätigt**.
5. **Q² ist nicht betroffen:** Pro halber Dekade in Q² (10⁻⁵·⁵ bis 10⁻⁰·⁵ GeV²) ist das Verhältnis McMule/korrekt = 1 innerhalb der Fehler (Abweichungen ≤ 0.5 % bei 0.4–2 % Fehler). Myon-Observablen werden von vielen Events mit ähnlichen Gewichten getragen. Für die Zählraten und den Ladungsradius ist das also unkritisch; betroffen sind seltene Events mit großem Gewicht (Photonen).
6. **Mögliche Abhilfe** (mit Marco klären): eine gemeinsame Obergrenze w_max für alle Iterationen (dann werden die Iterationen richtig gewichtet), oder pro Event das Gewicht Σw/(Zahl der Überlebenden) schreiben und die Iterationen danach gemeinsam unweighten. Übersampeln von R und ein kleines ξ_c verringern das Problem, weil die R-Gewichte kleiner werden und seltener w_max bestimmen.

## Strahlrichtung und -position in TGEANT (07.12.)

- Im ROOTFile-Modus (unsere McMule-Events) nimmt TGEANT **Position (X, Y) und Richtung des Strahlmyons aus unserer ROOT-Datei** (`T4ROOTFileBeam.cc`). `lhe_to_root` schreibt X = Y = 0 und Richtung exakt entlang z → beim Streu-Event fehlen Strahlfleck (~5 × 9 mm rms) und Divergenz (~0.7 mrad rms).
- TGEANT verteilt aber den **Vertex entlang des Targets** selbst zufällig (`T4Extrapolate::extrapAndCalcTargetDist` → `getRndmTargetDist`) und rechnet den Energieverlust bis zum Vertex dazu.
- Die Strahldatei wird nur für die **Pile-up-Myonen** benutzt (die haben echte Position und Richtung).
- Falls nötig (Frage an Jan): In `lhe_to_root` pro Event ein Strahlteilchen aus der Strahldatei ziehen und das Event entsprechend drehen und verschieben.

## Unweighting-Normierung: was man tun kann (07.12.)

- Für Q² (Ladungsradius) unkritisch (≤ 0.5 %), betroffen sind seltene Events mit großem Gewicht (Photonen).
- Abhilfe: (1) im eigenen Generator-Programm (`Code/mcmule_oversample`) eine gemeinsame Obergrenze w_max für alle Iterationen oder korrekte Gewichte pro Iteration (Σw / Zahl der Überlebenden) – vorher mit Marco klären; (2) ohne Codeänderung abschwächen mit ξ_c = 0.001 und Übersampeln (kleinere R-Gewichte bestimmen seltener w_max); (3) weniger, größere Iterationen gehen schlecht, weil jede Iteration komplett im Speicher liegt (~5.5 GB bei nenter 5000).

## Integration mit Strahlenergie aus der Strahldatei (08.12., automatisch ausgewertet)

Lauf `evtgen_07_12_beamfile_xi0001_NLO0R` (Job 4880009, `userfile_beamfile.f95`, ξ_c = 0.001, Statistik 20000,25,80000,50, Seeds NLO0 77907 / R 68862), fertig 08.12. 15:49. χ²: NLO0 0.71, R 1.06.

| Lauf | NLO0 [µb] | R [µb] | NLO0 + R [µb] | gegenüber ohne Beamspread |
|---|---|---|---|---|
| ohne Beamspread, ξ_c = 1 | 26206.70110(43) | 0.56094(128) | 26207.26203(135) | – |
| ohne Beamspread, ξ_c = 0.001 | 26204.62458(42) | 2.63950(121) | 26207.26407(128) | – |
| Gauß σ/E₀ = 3.8 %, ξ_c = 1 | 26320.85638(2992) | 0.56051(137) | 26321.41689(2995) | +0.436 % |
| **Strahldatei, ξ_c = 0.001** | 26341.85795(932) | 2.63896(125) | **26344.49691(940)** | **+0.524 %** |

- **Strahldatei − Gauß = +23.08 ± 0.03 µb = +0.088 %.** Das ist mehr als die grobe Schätzung vom 07.12. (+0.04 %), lässt sich aber vollständig erklären: Der Wirkungsquerschnitt im festen Winkelbereich (θ_μ > 0.0316 mrad) wird von kleinem Q² dominiert, und Q²_min ≈ E²θ²_min → σ ∝ 1/E² ungefähr. Mittelt man über die Strahlenergie, gilt σ_BS/σ₀ ≈ ⟨(E₀/E)²⟩ ≈ 1 + 3(σ_E/E₀)² − 2(⟨E⟩ − E₀)/E₀:
  - Gauß (σ_E/E₀ = 3.8 %, ⟨E⟩ = 100 GeV): 3 × 0.038² = **+0.433 %** (gemessen +0.436 %) ✓
  - Strahldatei (rms 3.984 %, ⟨E⟩ = 99.977 GeV): 3 × 0.03984² + 2 × 0.00023 = 0.476 % + 0.046 % = **+0.522 %** (gemessen +0.524 %) ✓
  - Der Unterschied zum Gauß kommt also je zur Hälfte von der größeren Breite (rms 3.98 statt 3.80 GeV) und vom etwas tieferen Mittelwert (99.977 statt 100 GeV).
- **Ebeam-Histogramm** (`McMule_Results/Figures/08_12_ebeam_integration/08_12_ebeam_integration.png`, Skript `Code/plot_ebeam_integration.py`): Die Integration mit Strahldatei hat genau den Bereich 88.69–112.09 GeV und die Form der Strahldatei (rms 3.98 GeV). Der Gauß ist oben spitzer und reicht bis 85/115 GeV. Die σ-gewichteten Verteilungen liegen beide etwas tiefer als die Strahlverteilung (Mittel 99.66 bzw. 99.71 GeV), weil kleinere Strahlenergie einen größeren Wirkungsquerschnitt bedeutet (σ ∝ 1/E²).
- Die Fehler sind mit Strahldatei 3× kleiner als mit Gauß (0.009 statt 0.030 µb), weil nur eine statt zwei Zufallszahlen für die Strahlenergie gebraucht wird und VEGAS die glattere Abhängigkeit besser abtastet (Vermutung).
- Die Integration ist damit bereit als Grundlage für die Produktion (nach den Entscheidungen im Meeting und dem `EVENT_DISTANCE`-Test, ToDo 4b).

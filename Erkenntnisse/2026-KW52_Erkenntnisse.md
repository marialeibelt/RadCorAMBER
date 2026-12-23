# Erkenntnisse KW52 (21.–27.12.2026)

Gesammelt aus den Gespraechen ab 21.12. Alle Zahlen fuer E_μ = 100 GeV, sofern nicht anders angegeben. Entscheidungen stehen in
`meetings/2026-KW52_ToDo.md` (Abschnitt „Entscheidungen Gespraech mit Jan“); hier steht, was wir dabei gelernt haben.

## Finale AMBER-Kinematik (Strahldatei, ξ_c = 10⁻⁵): Groesse der Korrektur (21.12.)

- LO 252.277 µb; A (virtuell, Vakuumpolarisation) +2.95769 µb (+1.17 %); F −1.25092 µb; R +1.49885 ± 0.00029 µb;
  F + R = +0.248 µb (+0.10 %). **NLO = 255.483 µb → +1.27 % gegenueber LO.**
- Vorlaeufiger Check: LO + A + F = 253.984 µb gegen den laufenden NLO0-Lauf 253.982 µb (Job 4880552, Endwert folgt).
- Photonrate relativ zu σ_NLO: E_γ > 100 MeV 0.38 %, > 207 MeV 0.35 %, > 1 GeV 0.28 %, > 10 GeV 0.16 %.

## R(E_γ ≤ ε) im Rest-Sample: warum McMule es nicht erzeugen kann und warum man es weglassen darf (21.12.)

- Der Generator verteilt die Aufrufe proportional zum Betrag des Integrals auf die Pieces:
  `ncall_i = int(ncall · |avgi_i| / Σ|avgi|)` (`src/mcmule_header.f95` Z. 360–365). R(E_γ ≤ 1 MeV) ist 3.8·10⁻⁸ von NLO0 → **0 Aufrufe**.
- In `PREPARE_VEGAS` (`src/vegas_m.f95` Z. 155) wird dann `ng = int((ncall/50)**(1/ndim)) = 0`, daraus `k = 0` und `ncall/k`
  → Division durch null (SIGFPE). Alle vier Testjobs (EDtest alt/neu) sind genau daran gestorben; lokal mit gdb bestaetigt.
- Beitrag: 3.8·10⁻⁸ von σ_NLO, also ~27 von 700 M Events (+0.0010 µb). **Weglassen ist gut begruendbar und muss in die Arbeit**
  (Maria 21.12.). σ_NLO selbst bleibt exakt, weil es als NLO0 + R ohne Photon-Schnitt gerechnet wird.
- Der Generator kann auch ein einzelnes Piece (`npieces = 1`, 4. Zeile der Runcard) → Rest-Sample = nur NLO0.

## Getrennte Samples haben keine negativen Gewichte → `EVENT_DISTANCE` hat nichts mehr zu tun (21.12.)

- Lokal getestet: 2.2 M NLO0-Events (Grid `evtgen_19_12_EDtest_new`, 3 Iterationen) → schlechtestes Gewicht +1.2·10⁻⁷;
  1.8 M Events R mit E_γ > 100 MeV → schlechtestes Gewicht ~10⁻¹⁷, ebenfalls positiv.
- Cell Resampling verrechnet nur negative mit positiven Events in der Nachbarschaft. Ohne negative Events aendert es nichts,
  egal wie die Distanz definiert ist. Wichtig war die Distanz nur bei der gemeinsamen Erzeugung NLO0 + R mit Gegen-Events
  (402 gegen 70 zu grosse Zellen).
- Die neue Distanz (5 MeV, 15 µrad, 0.1 Dekaden in log E_γ, plus Strahlenergie-Term) **bleibt im Produktions-Userfile eingebaut**,
  falls doch einmal ein negatives Event auftritt.
- Die Integration haengt nicht von der Distanz ab: NLO0 „neu“ = „alt“ = 26340.5 µb, R „neu“ = „alt“ = 0.00100125 µb (gleicher Seed).

## CU-Events: Mittelwert der Gewichte liegt unter dem Integral → absolute Normierung aus dem Integral nehmen (21.12. abends, Kettentest)

- Rest-Sample (nur NLO0, Grid `EDtest_new`, Integral 26,340 µb = `<init>`-Zeile im LHE, 6.7647·10⁻⁵ MeV⁻²):
  - gewichtet (Features `V`): Mittelwert der Event-Gewichte 26,205 µb (nenter 10) bzw. 26,317 µb (nenter 200) → passt;
  - nach `VCU`: jede Iteration bekommt ein eigenes, festes Gewicht (bekannt, KW50). Diese Werte liegen 5–8 % unter dem Integral
    (Kettentest, nenter 10, itmx 5: 24,374–25,081 µb in allen 20 Iterationen; lokal nenter 200: 26,357 / 24,104 / 24,162 µb).
  - Einmal (lokal, nenter 10, itmx 3) bekam eine ganze Iteration (2712 Events) das Gewicht 0.4 µb. Diese Events wirft der Konverter
    beim zweiten Accept/Reject praktisch alle weg; die Form bleibt richtig, es kostet nur Events.
- Alte Produktion (24.11., NLO0 + R, mit negativen Events): Mittelwert 22,143 µb gegen `<init>` 26,207 µb (dort nicht direkt
  vergleichbar, weil die Gegen-Events den Mittelwert senken).
- **Folge:** `lhe_to_root.cpp` schreibt in `RunInfo` σ = Mittelwert der Gewichte. Fuer CU-Samples ist das um einige Prozent zu klein.
  Die Form der Verteilungen ist nicht betroffen (nach dem zweiten Accept/Reject haben alle Events dasselbe Gewicht).
  **Vorschlag:** absolute Normierung aus dem Integral (bzw. `<init>`) / Zahl der Events. Ursache in McMules `UNWEIGHT` noch nicht
  verstanden; mit Maria besprechen, ggf. Marco/McMule fragen. Mehr Punkte pro Iteration verringern den Effekt vermutlich.

## Zweite Wahrheitsgroesse relativ zum TGEANT-Strahl (21.12.)

- Gibt es schon im u300 (`Code/phast_user/u300_PRM_mu_p.cc` Z. 1197–1198): `theta_mu_TGEANT_MC_beam_mrad` = Winkel zwischen Myon
  und TGEANT-Strahl am Vertex, `Q2_TGEANT_MC = −(p_beam − p_μ')²` mit diesem Strahl.
- Bedeutung: was ein perfekter Detektor in dieser Simulation messen wuerde. Generator-Wahrheit: `Q2_mcmule_lep_MC`,
  `Q2_mcmule_had_MC`, `E_beam_mcmule_MC`.
- Auswertung: rekonstruiert − strahlrelativ = Detektoraufloesung; strahlrelativ − McMule = Effekt der Strahlneigung.
  Die Simulation selbst aendert sich dadurch nicht.

## Warum der ξ_c-Scan fuer das Spektrum bis 10⁻¹⁰ MeV neu laufen muss (21.12.)

- Das `logEph`-Histogramm in `userfile.f95` beginnt bei log10(E_γ/MeV) = −4. Alles darunter landet in einem Unterlauf-Bin,
  deshalb bricht der Plot bei 10⁻⁴ MeV ab. Neues Userfile `userfile_xiscan_logE-10.f95` (nur die Grenze −10), nur R neu.

## Nebenstudie festes θ_μ': schmale Photonenergie-Baender (21.12.)

- 95–100 MeV mit Standard-Statistik (20000 Vorlauf-Punkte): VEGAS findet den Phasenraum nicht (NaN, „unable to find the phase
  space“, STOP 9). Das Band ist im Verhaeltnis zum ganzen Phasenraum zu schmal. 95–105 MeV mit 10× Punkten laeuft; 95–100 MeV
  laeuft mit 25× Punkten.
- θ_γ wird nie geschnitten (Jan 21.12.).

## Nebenstudie festes θ_μ': Vulkan und Dip-Tiefe (21.12.)

- Ohne Drehung ist die Photonverteilung azimutsymmetrisch → dσ/dΩ = (dσ/dθ_γ)/(2π θ_γ) direkt aus dem th5-Histogramm, ohne Events.
  Plots `Code/plot_thetafix_volcano.py` → `McMule_Results/Figures/21_12_thetafix_volcano/`.
- Dip-Tiefe = dσ/dΩ im innersten Bin / Maximum des Kraterrands:

  | θ_μ'    | weich 1–100 MeV | alle > 1 MeV | sichtbar > 200 MeV |
  |---------|-----------------|--------------|--------------------|
  | 10 mrad | 0.046           | 0.70         | 0.70               |
  | 3 mrad  | 0.27            | 0.52         | 0.58               |

- Weiche Photonen: tiefer Krater, Rand bei ~1 mrad. Harte Photonen: Krater fast aufgefuellt, Rand enger (0.4–0.7 mrad).
- **Vermutung, nicht belegt:** Im eikonalen (weichen) Grenzfall ist die Abstrahlung genau in Myonrichtung exakt null. Bei harten
  Photonen fuellt ein Helizitaetsflip-Anteil (∝ m_μ², waechst mit dem Energieanteil des Photons) den Dip auf. Quelle noch suchen.
- Bei 3 mrad ist der weiche Dip flacher, vermutlich weil sich die Kegel um ein- und auslaufendes Myon (3 mrad ≈ 2.8/γ) ueberlappen.

## Nebenstudie festes θ_μ': Ringe aus Sicht des ECAL2 (21.12.)

- Fuer die gedrehte 2D-Karte braucht man Events (McMule fuellt nur 1D-Histogramme). Sie kommen direkt aus den vorhandenen
  Integrations-Grids (Generator, ein Piece, keine neue Integration, ~2 min). Photonen werden ins Labor geboostet und geradlinig auf die
  ECAL2-Ebene projiziert (D = 36.452 m, kein Magnet, kein Detektor). `Code/plot_thetafix_ecal_view.py` →
  `McMule_Results/Figures/21_12_thetafix_ecal_view/`.
- **Gewichtete statt ungewichteter Events:** Nur ~1 % der Aufrufe liegen im Winkelfenster ±0.1 mrad, und das Entgewichten behaelt
  davon nur ~1 % (erster Versuch: 64 Events bei 10 mrad). Mit Feature `u` (kein Unweighting) werden alle Events mit Gewicht benutzt.
  Check: Anteil 1–100 MeV im Sample 0.3251 gegen 0.3250 aus der Integration (3 mrad); 0.059 gegen 0.071 bei 10 mrad (dort nur
  ~2700 effektive Events, Gewichte sehr ungleich).
- **Mehr Statistik (21.12. abends):** 16 Seeds fuer die vollen Laeufe, 4 fuer die weichen, je ~0.2–0.8 M gewichtete Events pro Seed.
  10 mrad alle: 2.8 M Events, effektiv 38,400, Anteil 1–100 MeV 0.0711 (Integration 0.0713). 3 mrad alle: 12.2 M, effektiv 525,000.
  10 mrad weich: 1.6 M, effektiv 536,000. 3 mrad weich: 1.4 M, effektiv nur 16,800, weil einzelne Events bis 1.6 % von σ tragen
  (weit aussen, x = 13–20 cm, wo das Grid kaum Punkte setzt; Summen der Gewichte pro Seed stimmen auf ~2 %).
- **Warum gewichtet besser ist als ungewichtet (fuer Plots):** Entgewichten behaelt jedes Event mit Wahrscheinlichkeit w/w_max →
  zufaellige Teilmenge, weniger Information. Aus denselben Events blieben ungewichtet nur ~850 (10 mrad alle), ~7000 (3 mrad alle),
  ~26,000 (10 mrad weich), ~240 (3 mrad weich). Ungewichtet braucht man fuer TGEANT (jedes Event kostet gleich viel Rechenzeit).
- Technisch: 16 parallele Generator-Prozesse auf einem Knoten haben sich blockiert (1 h, 66 min Systemzeit, ein Prozess mit SIGKILL
  beendet); mit 4 parallelen dauert alles 6.6 min.
- **Geometrie:** Abstand der Ringmitten auf ECAL2 = D·tan θ_μ' = 36.5 cm (10 mrad), 10.9 cm (3 mrad); Ringradius ≈ D/γ = 3.9 cm.
  Die Ringe beruehren sich erst bei θ_μ' ≈ 2/γ ≈ 2.1 mrad (bzw. ~2.5 mrad mit dem tatsaechlichen Maximum der weichen Photonen bei
  ~1.27 mrad, KW51). Bei 10 mrad war also nie eine Ueberlappung zu erwarten.
- **Beobachtung 3 mrad weich:** keine zwei sauberen Ringe, sondern ein Fleck mit Maximum zwischen den beiden Richtungen und zwei
  Loechern. Die Loecher liegen nicht genau auf Strahl und Myon, sondern ~1.2 cm nach aussen verschoben (bei −1.2 cm und ~12 cm).
  Vermutung (nicht belegt): Interferenz der Abstrahlung von ein- und auslaufendem Myon schiebt die Nullstellen auseinander.
- **Beobachtung 10 mrad alle Photonen:** dominiert von harten Photonen (93 % > 200 MeV), Streifen in der Streuebene auf der
  Gegenseite zum Myon bis ~−20 cm (~5 mrad). Vermutung (nicht nachgerechnet): Das Photon nimmt den Transversalimpuls auf, das Proton
  bekommt fast keinen Impulsuebertrag → kleines Q², σ ∝ 1/Q⁴ bevorzugt das.

## θ-fix: der „Komet“ – dritter Effekt neben Peaking und Spin-Flip (Maria/Jan 23.12.)

- Beobachtung: In der ECAL-Karte (gedreht, Myon bei +x) liegt bei **θ_μ' = 3 mrad** ein schmaler Streifen („Komet“) auf der
  **−x-Achse** (y ≈ 0), von ~−1 cm bis ueber den Bildrand (−15 cm). Zuerst hiess es „bei 10 mrad nicht zu sehen“; Maria hat
  nochmal geschaut (23.12.): **er ist in beiden Faellen da**, seine Lage haengt von der Photonenergie ab.
- Erklaerung (Maria/Jan): Konfiguration, in der das **Proton (fast) in Ruhe bleibt** und das Photon den Transversalimpuls des
  Myons ausgleicht. Das Myon kommt von links, trifft das ruhende Proton und geht unter dem festen Winkel θ_μ' raus; das Photon
  fliegt auf die Gegenseite, so dass die y-Komponenten sich aufheben (E_μ' sin θ_μ' = E_γ sin θ_γ) und die x-Projektionen zusammen
  die Laenge des einlaufenden Myons ergeben (E_μ' + E_γ ≈ E_μ). Das ist neben dem Peaking (Photon parallel zu ein-/auslaufendem
  Myon) und dem Spin-Flip (Loch in der Mitte) der **dritte Effekt**.
- Daraus folgt bei festem θ_μ': θ_γ ≈ θ_μ' · E_μ'/E_γ = θ_μ' · E_μ'/(E_μ − E_μ'). **Grosse Photonenergie ↔ kleiner Photonwinkel**
  (Kometenkopf nahe der Strahlachse), kleine Photonenergie ↔ grosser Winkel (Schweif nach aussen). Bei 3 mrad: x = −1 cm ↔
  θ_γ = 0.27 mrad ↔ E_γ ≈ 92 GeV; x = −15 cm ↔ θ_γ = 4.1 mrad ↔ E_γ ≈ 42 GeV. (Claude: in der Besprechungsnotiz stand „groessere
  Myonenergie ↔ kleinerer Photonwinkel“; nach der Formel ist es umgekehrt – grosse **Myon**energie = kleine Photonenergie =
  **grosser** Photonwinkel. Mit Maria klaeren; wird mit Events geprueft, ToDo Punkt 19.)
- Gemessen (23.12., gewichtete Events aus den Grids, `Code/thetafix_events.py`): Anteil an σ mit Proton fast in Ruhe
  (Q²_p = 2 M T_p < 1 % des elastischen Q² zum Myonwinkel): **3 mrad 15 %, 10 mrad 59 %** (elastisch-artig, Q²_p = 0.9–1.1 Q²_el:
  63 % bzw. 13 %). Photonenergie dieser Events (10/50/90 %): 3 mrad 48/68/83 GeV, 10 mrad 76/86/93 GeV. Die Photonen liegen wie
  erwartet gegenueber dem Myon (θ_γ,x ≈ −θ_μ' E_μ'/E_γ; Abweichung im Median 0.1 mrad bei 3, 0.6 mrad bei 10 mrad, weil das
  Proton nicht exakt ruht).
- **Winkel-Scan 2–15 mrad (23.12. nachts, 8 × 10,000 nenter pro Winkel, `Code/plot_thetafix_comet.py`):** Es gibt **keine
  Schwelle** – der Komet ist ab 2 mrad da, sein Anteil waechst stetig mit θ_μ', der elastisch-artige Anteil faellt:

  | θ_μ' [mrad] | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 10 | 15 |
  |---|---|---|---|---|---|---|---|---|---|
  | Komet (Q²_p < 0.01 Q²_el) | 0.13 | 0.15 | 0.19 | 0.24 | 0.30 | 0.37 | 0.44 | 0.56 | 0.74 |
  | elastisch-artig (0.9–1.1) | 0.67 | 0.64 | 0.58 | 0.51 | 0.43 | 0.35 | 0.27 | 0.15 | 0.02 |
  | Median E_γ der Kometen-Events [GeV] | 54 | 63 | 70 | 74 | 77 | 80 | 82 | 84 | 89 |

  (10 mrad jetzt 0.56 statt 0.59 – mehr Events als beim ersten Blick.) Die Kreuzung liegt bei ~7 mrad. Mit wachsendem θ_μ'
  wandert der Komet zu hoeheren Photonenergien. Sichtbar im ECAL ist er also immer; ob er „auffaellt“, haengt vom Anteil und
  davon ab, wie weit er bei der jeweiligen Photonenergie von der Strahlachse weg liegt.
- **Maria Punkt 6 bestaetigt:** In `23_12_thetafix_{N}mrad_comet_vs_Egamma.png` liegen die Events bei allen Winkeln auf der Kurve
  θ_γ,x = −θ_μ'(E_μ − E_γ)/E_γ: grosse E_γ ↔ kleiner Winkel (nahe Strahlachse), kleinere E_γ ↔ weiter nach −x.
- Bei 15 mrad liegt im Ringplot (gedreht, |θ_γ,y| < 0.3 mrad) das Maximum nahe θ_γ,x ≈ −1 mrad, also nahe der Strahlachse auf der
  Gegenseite des Myons, nicht am Myon (15 mrad). Das passt zum Kometenkopf; nicht weiter geprueft.

## θ-fix: Band 200–300 MeV – der Uebergang liegt viel hoeher (23.12.)

- Bei 10 und 15 mrad hat das Band E_γ = 200–300 MeV dieselbe Form wie 1–100 und 95–105 MeV (Ringe um beide Myonen, tiefes Loch):
  Dip-Tiefe 0.047 (10 mrad; weiche Baender 0.046) bzw. 0.029 (15 mrad). „Sichtbar, > 200 MeV“ dagegen 0.70 bzw. 0.81.
- Folgerung: Die Form von „> 200 MeV“ kommt nicht von Photonen knapp ueber 200 MeV, sondern von Photonen > 300 MeV.
  Vermutung (nicht geprueft): vor allem die harten Kometen-Photonen (Median-E_γ der Kometen-Events 84 bzw. 89 GeV). Der Uebergang weich → sichtbar ist also kein Effekt um 200 MeV. Wo genau er liegt (GeV-Bereich?),
  ist noch nicht gemessen – dafuer braeuchte es Baender bei einigen GeV bis zig GeV. 3 mrad folgt (~18 Uhr).

## θ-fix: Rotation mit φ_μ' = 1 ± 0.05 rad geprueft (23.12.)

- Laeufe `evtgen_23_12_thetafix{3,10}mrad_phi1rad_R`: nur Events mit Myon bei φ = 1 ± 0.05 rad, Drehung um festes 1 rad
  (`Code/plot_thetafix_phicheck.py`, Plots in `23_12_thetafix_phicheck/`).
- Drehunabhaengige Profile stimmen mit dem Standardlauf ueberein: Winkel zur Strahlachse χ²/ndf = 102/100 (3 mrad) und 103/100
  (10 mrad); Winkel zum auslaufenden Myon 107/100 (3 mrad) und 179/100 (10 mrad). Bei 10 mrad kommt der hohe Wert von einzelnen
  Spitzen im **Standardlauf** (bei 2 und 2.7 mrad), die φ-Kurve ist dort glatt; nach Augenmass kein systematischer Unterschied.
- Schnitt in der Streuebene: 436/100 (3 mrad), 215/100 (10 mrad). Erwartet, weil bei fester Drehung das Myon bis 0.05 rad neben
  der x-Achse liegt (0.15 bzw. 0.5 mrad in y, vergleichbar mit dem Schnitt |θ_y| < 0.3 mrad); die Formen sehen gleich aus.
- Laborbild (Events aus dem Grid, nicht gedreht): Myon bei φ = 0.950–1.050 rad (Mittel 1.000); das ganze Photonmuster – Ring um
  das Myon mit Loch, Ring um die Strahlachse und der Komet auf der Gegenseite (φ = 1 + π) – liegt entlang φ = 1 rad.
  → Das Spektrum dreht sich als Ganzes mit; die Drehung pro Event im Standardlauf ist richtig.

## Produktion: Generierung und Unweighting (23.12.)

- Rest-Sample (nur NLO0): 34 % der Punkte ueberleben das Unweighting, ~195,000 Events pro Iteration bei nenter 760;
  730 Jobs à 1:40 min → 711 M erzeugt, 690 M nach der zweiten Annahme/Verwerfung im Konverter (97 %).
- Photon-Sample (R, E_γ > 1 MeV): Die Gewichte haben einen sehr langen Auslaeufer; das Unweighting pro Iteration richtet sich nach
  dem groessten Gewicht der Iteration. Grosse Iterationen sind deshalb ineffizient (1 M Punkte: 0.01 % ueberleben), kleine viel
  besser (8,500 Punkte: 0.2–0.7 %). Gewaehlt: nenter 10, itmx 2000 → ~16,000 Events pro Job in 2 min; Konverter behaelt 28 %.
- Warum die Formen trotzdem stimmen: Jede Iteration gibt ihren Events das Gewicht Σw/n (n = angenommene Events); die zweite
  Annahme/Verwerfung im Konverter gegen das groesste dieser Gewichte macht die Events gleich schwer, im Erwartungswert ∝ |M|².
  Nur die Normierung aus dem Mittel der Gewichte ist verzerrt (Photon −10 %, Rest −6 %) → immer σ_Integral/N verwenden.

## Kettentest Rest-Sample: Kette laeuft, aber Vertex-Effizienz bricht im Analysebereich ein (22.12.)

- Rest-Sample (nur NLO0, Produktions-Userfile, 52,055 Events) durch die ganze Kette: TGEANT 54/54, tgeant_to_root 54/54 (jedes Event
  genau ein Partner), CORAL/PHAST 54/54 → 52,055 Eintraege in `UserEvent300/PRM`. Event-IDs eindeutig, McMule-Wahrheit ueberall gefuellt,
  rekonstruiertes Myon = MC-Myon in 99.9 %. Strahlrekonstruktion: Steigung reco − MC im Mittel 0, rms 0.08 mrad (x), 0.04 mrad (y).
- **Vertex-Effizienz gegen den wahren Myonwinkel** (alle Events haben 2 rekonstruierte Spuren):

  | θ_wahr [mrad] | < 0.2 | 0.2–0.25 | 0.25–0.3 | 0.3–0.4 | 0.4–0.6 | 0.6–1 | 1–2 |
  |---|---|---|---|---|---|---|---|
  | Vertex gefunden | 98–99 % | 96 % | 85 % | 58 % | 27 % | 3 % | 5 % |

- Genau im Analysebereich (θ ≳ 0.32 mrad ↔ Q² ≳ 10⁻³ GeV²) fehlt meist der Vertex: von 484 Events mit wahrem Q² im Bereich haben 157
  einen Vertex, 13 ein rekonstruiertes Q² im Bereich. Die Effizienz fuer „700 M rekonstruiert“ ist so nicht bestimmbar.
- **Ursache (geprueft 22.12.):** Tracking-Zone 1 in `PRM_MC.opt` ist `define zone -7700 -1700 before the target`, das Target liegt
  aber bei z = −3200 mm. Damit liegen auch die Detektoren HINTER dem Target (SP03/FT03, z = −2020 … −1775 mm) in der Strahl-Zone: die
  „Strahlspur“ geht in 100 % der Events von −7600 bis −1775 mm, nimmt also die ersten Treffer des gestreuten Myons mit. Bei kleinem θ
  merkt der gerade Fit den Knick nicht, bei groesserem θ steigt χ²/ndf der Strahlspur (0.8 bei θ < 0.1 mrad, 5.8 bei 0.3–0.4, 22.6 bei
  0.6–1 mrad). Der Vertex-Finder sucht den naechsten Annaeherungspunkt nur zwischen Ende Strahlspur − 20 cm und Anfang Myonspur + 20 cm
  (`coral/src/vertex/Kalman/FindPrimary.cc`), also bei z > −1975 mm; der wahre Vertex (≈ −3200 mm) liegt ausserhalb. Auch gefundene
  Vertices liegen in z median 0.4–1.5 m daneben. Herkunft: `PRM_MC.opt` ist Martin Hoffmanns `coral/src/pkopt/trafdic.tg.p2022_withoutRich_twoZones.opt`
  (Jan./Feb. 2026); dessen Block am Ende (Zonen neu fuer Target bei −43 m, RefPlane/RefBeam) wurde am 13.10. auskommentiert, weil
  unsere Geometrie das Target bei −3.2 m hat – ohne die Zonen an −3.2 m anzupassen. Klaeren mit Martin.

## Kleinere Ergebnisse (22.12.)

- **Finaler AMBER-Lauf, Endcheck:** NLO0 = 253.9825 µb, LO + A + F = 253.9842 µb (−6.9·10⁻⁶ relativ, ~13 VEGAS-Fehler → die Fehler sind
  eher unterschaetzt). Korrektur (NLO − LO)/LO = +1.270 %.
- **ξ_c-Scan bis 10⁻¹⁰ MeV:** Spektrum fuer kleine ξ_c flach bei ~0.69 µb/Dekade; kein Bin negativ, weil die Gegen-Events (E_γ = 0) im
  Unterlauf-Bin landen.
- **θ-fix, 95–105 MeV:** Dip-Tiefe und Ringform wie bei 1–100 MeV → Photonen um 100 MeV strahlen noch eikonal.
- **Photon-Sample-Integration (Produktion):** σ(R, E_γ > 1 MeV, ξ_c = 10⁻⁵) = 4.0222 ± 0.0013 µb.

## Referenz fuer das Aussehen der Plots: Doktorarbeit Jan Friedrich (21.12., Maria)

- J. M. Friedrich, „Messung der Virtuellen Comptonstreuung an MAMI zur Bestimmung Generalisierter Polarisierbarkeiten des Protons“,
  Diss. Mainz 2000, https://download.uni-mainz.de/fb08-kpha1/doctor/friedrich.pdf (Begleitpaper arXiv:hep-ex/0007053).
- **Seine Diagramme sind die Referenz, wie meine Plots aussehen sollen** (Maria 21.12.):
  - Abb. 2.3 (S. 28): 3D-Gitter des Peaks um das einlaufende Elektron, bei θ = 0 aufgeschnitten, Dip „auf praktisch 0“ (~0.02°);
  - Abb. 2.6 (S. 32): 2D-Graustufenkarten, MC gegen exakt, Ring mit Loch;
  - Abb. C.1 (S. 78): 3D-Gitter ueber 4π, log z, zwei Spitzen (ein- und auslaufendes Elektron);
  - Abb. C.2 (S. 79): Zoom, Vulkan mit flacher Spitze, linear.
- Eine physikalische Ursache fuer den Dip (Helizitaet, Masse) nennt die Arbeit nicht.

## Technisches (21.12.)

- Alle `evtgen_*`-Laufordner liegen jetzt in `/nfs/momos/user/mleibelt/McMule_Runs/`; Skripte nutzen `RUNS = BASE / "McMule_Runs"`.
- SGE-Logs `McMule_Gen4vecs.o<job>` gehen nach `logs/McMule_Gen4vecs/` (nicht im Git). Inhalt: Knoten, Start/Ende, Userfile,
  Zielordner, McMule-Ausgabe (Iterationen, χ², Fehlermeldungen). Die eigentlichen Ergebnisse stehen in den Laufordnern.
- Claude-Installation liegt per Link auf momos (`~/.local/share/claude → /nfs/momos/user/mleibelt/.local_share_claude`).
- Echtzeit TGEANT: ~190,000 CPU-h / 600 Slots ≈ 13 Tage, CORAL ~1 Tag → ~14 Tage, geteilt durch die Effizienz der Kette.

# Erkenntnisse KW51 (14.–20.12.2026)

Gesammelt aus den Gespraechen seit 10.12. Alle Zahlen fuer E_μ = 100 GeV, ohne Beamspread.

## Was ist ξ, was ist E*_γ – und wie haengt das mit der Laborenergie zusammen?

- **E*_γ** = Photonenergie im **Schwerpunktsystem** (CMS) von einlaufendem Myon + Proton. Dort wuerfelt McMule das Photon:
  `mcmule-event-generator/pre/phase_space.f95`, `PSX3_FKS` (Z. 1717–1720): `q3 = 0.5*sqrt(scms)*xi3*q3` → **ξ = 2E*_γ/√s**.
- **ξ_c aus dem Menue ist normiert:** `src/integrands.f95` (Fall `mp2mpR`, Z. 1452) `xicut = xinormcut*(1.-(me+mm)**2/scms)` → ξ_cut = ξ_c · ξ_max,
  ξ_max = 1 − (m_μ+m_p)²/s = **0.9942**. ξ_c = 1 heisst „ganzer Phasenraum“.
- s = 188.5 GeV², √s = 13.73 GeV, γ = 7.35. Lorentz-invariant: E*_γ = k·P/√s mit P = p_μ + p_p, also
  **ξ = 2 E_γ^lab (E_tot − p_μ cos θ_lab) / s**, E_tot = E_μ + m_p.
- Umrechnungsfaktor E_γ^lab pro Einheit ξ: θ_lab = 0: 100.5 GeV; 4 mrad: 100.4; 10 mrad: 99.9; 30 mrad: 95.9; 100 mrad: 65.6;
  θ* = 90°: 50.5 GeV; θ* = 180°: 0.47 GeV (Faktor ~200 je nach Richtung).
- **100.5 GeV ist nur ein Faktor, keine Energie:** ξ erreicht hoechstens ξ_max = 0.9942 → E_γ^lab,max = **99.89 GeV** < E_μ.
- Vorwaerts (θ_lab ≈ 0): ξ ≈ E_γ^lab / E_μ, also **ξ_c ↔ ε = ξ_c · 100.5 GeV** (10⁻³ ↔ 100 MeV, 10⁻⁵ ↔ 1 MeV, 10⁻⁹ ↔ 0.1 keV, 10⁻¹¹ ↔ 1 eV).
  Fuer Myon-Bremsstrahlung (fast kollinear zum Myon, θ_μ ≤ 4 mrad) gut auf < 1 %.

## Was die ξ_c-Steigung im Soft-Photon-Cross-Check wirklich misst

- FKS: R(ξ_c) = ∫ [f(ξ) − θ(ξ_c − ξ) f(0)] dξ/ξ; f(0) = Eikonal-Limit × LO. Eine Dekade in ξ_c verschiebt nur die Grenze des Gegenterms ∝ 1/ξ
  → R aendert sich pro Dekade **immer** um f(0)·ln 10, unabhaengig davon, wo ξ_c liegt. NLO0 enthaelt denselben Term mit umgekehrtem Vorzeichen.
- Beleg: R(ξ_c) aendert sich zwischen ξ_c = 1 und 0.1 um 0.694 µb, das echte Spektrum hat in der Dekade 10–100 GeV aber 0.821 µb.
- Der Photon-Cut-Scan (0.1 keV–10 MeV) misst dagegen das **echte** Spektrum, das dort eikonal ist → gleiche Steigung 0.692 µb/Dekade.
  Aussage des Plots: Das Real-Matrixelement verhaelt sich bei kleinen E_γ genau wie der FKS-Gegenterm.
- **ξ_c passend zu ε waehlen** (Abschaetzung aus vorhandenen Laeufen, genaue Werte aus den Laeufen vom 15.12.):
  R(ξ_c) − R(E_γ > ε) ≈ 0.003 µb (10⁻⁴ ↔ 10 MeV), 0.002 µb (10⁻³ ↔ 100 MeV), 0.03 µb (0.01 ↔ 1 GeV), 0.43 µb (0.1 ↔ 10 GeV).
  → Im eikonalen Bereich (bis ~100 MeV) passt die Zuordnung auf ~10⁻⁷ von σ, darueber nicht mehr (Hoecker im Spektrum bei 1–10 GeV).
- Fit im Cross-Check-Skript: Es zieht den Referenzpunkt ab und rechnet dessen Fehler in jeden Punkt ein (doppelt gezaehlt, Korrelation ignoriert).
  Richtig: Rohwerte mit eigenen Fehlern fitten. Steigungen aendern sich nicht (0.6924 ± 0.0005, 0.6928 ± 0.0006, −0.6922 ± 0.0002, Summe +0.0006 ± 0.0006 µb/Dekade),
  nur die Fehler (~20 % kleiner). Photon-Cut-Scan: χ²/ndf = 9.6/4 (eine Dekade 0.1 MeV → 10 keV mit 0.700 statt ~0.69, ~2.5 σ, vermutlich Statistik).

## Photon-Cut: wann ist er „egal“?

- R allein ist nur mit Cut endlich; R(E_γ > ε) ist eine physikalische Groesse.
- **NLO0(ξ_c) + R(E_γ > ε) zaehlt doppelt**, wenn ε < ξ_c · 100 GeV: NLO0 enthaelt die weichen Photonen bis ξ_c schon, der Cut wirft in R auch alle
  Gegen-Events weg. Mit ξ_c = 0.001: ε = 0.1 keV → R(E_γ>ε) − R(ξ_c) = 6.789 − 2.640 = **+4.15 µb** (1.6·10⁻⁴ von σ), ε = 1 eV → ~+5.5 µb.
- **Variante B (exakt):** Photon-Sample R(E_γ > ε) (nur echte Photonen, alle Gewichte positiv) + Rest-Sample NLO0 + R(E_γ < ε) (Gegen-Events mit
  E_γ = 0 bleiben drin) = σ_NLO fuer jedes ε. Mit ξ_c = ε/100.5 GeV bleibt der R-Anteil im Rest-Sample winzig (kaum negative Events).
  Dann ist ε wirklich egal, solange es unter der Nachweisschwelle liegt. Folgen: Photon-Defizit aus dem Unweighting betrifft das Photon-Sample nicht,
  Uebersampeln unnoetig, eigenes Photon-Studien-Sample unnoetig, im Rest-Sample ist der Photon-Term in `EVENT_DISTANCE` mit E₀ = ε immer null.
- Erwartete Photon-Events bei 700 M (700 M × σ_R(E_γ > ε)/σ_NLO, σ_NLO = 26207 µb): > 1 MeV ~107,000, > 10 MeV ~89,000, > 100 MeV ~70,000, > 1 GeV ~51,000;
  pro Dekade 1 MeV–100 MeV ~18,500, 0.1–1 GeV ~19,200, 1–10 GeV ~29,200, 10–100 GeV ~21,900. Bisherige CU-Samples (ξ_c = 1): ~6·10⁻⁵ Photon-Events
  pro Event = ~45 % der Erwartung fuer > 10 MeV; ξ_c = 0.001: ~67 %.

## Von Wirkungsquerschnitten zu Events (Plot `15_12_photon_spectrum_nlo0.png`, 15.12.)

McMule liefert keine Events, sondern Wirkungsquerschnitte: integrierte Werte (µb) und differentielle Histogramme
(µb pro Einheit der Variable). Events sind die **erwartete Anzahl bei ungewichteter Erzeugung von N_tot Events**:

  N_bin = σ_bin / σ_NLO · N_tot,  hier N_tot = 700 M, σ_NLO = 26,207 µb (100 GeV fest, 0.0316–4 mrad, ξ_c = 1).

Jedes ungewichtete Event traegt dann σ_NLO / N_tot ≈ 3.7·10⁻⁵ µb.

- **Spektrum:** Das `logEph`-Histogramm ist dσ/dlog₁₀E_γ in µb pro Dekade (Wert = Bin-Inhalt / Bin-Breite).
  σ in einem Bin der Breite Δ: σ_bin = (dσ/dlog₁₀E_γ) · Δ. Im Plot ist Δ = 0.1 Dekade, das Plateau liegt bei
  0.692 µb/Dekade → 0.0692 µb pro Bin → **~1,850 Events pro 0.1 Dekade** (~18.5k pro Dekade).
- **E_γ=0-Bin:** aus den integrierten Werten, nicht aus einem Histogramm.
  Fuer einen Photon-Cut ε: σ(E_γ=0-Bin) = σ_NLO − R(E_γ > ε); fuer NLO0: σ = NLO0(ξ_c). Dann dieselbe Umrechnung.
  Bei ε = 0.1 keV: 699.82 M Events; pro Dekade tieferem ε wandern ~18.5k Events vom E_γ=0-Bin ins Spektrum.
- **Statistik:** Die Zahl ist ein Erwartungswert. Ein echtes Sample schwankt darum mit Poisson-Fehler √N,
  z. B. ±43 (2 %) bei 1,850 Events pro Bin.
- **Netto-Events:** Im E_γ=0-Bin stecken auch die negativ gewichteten Counter-Events (R bei E_γ = 0) bzw. negative
  NLO0-Beitraege. „Events“ heisst dort positive minus negative Events (vgl. Entscheidung 1e: negative Events als eigenes
  Sample, dann abziehen).
- **Gueltigkeit:** Die Zahlen gelten fuer 100 GeV fest und 0.0316–4 mrad. Mit Strahlenergieverteilung und
  AMBER-Kinematik (0.316–2 mrad) aendern sich σ_NLO und die Anteile → mit den neuen Laeufen neu rechnen.

**Binbreite im Plot:**
- Die farbigen Linien sind die einzelnen Laeufe in ihrer eigenen Aufloesung: 500 Bins von log₁₀(E/MeV) = −4 bis 5.1,
  also **Δ = 0.0182 Dekade** (die 6 alten Cut-Laeufe). Die neuen Laeufe (Userfiles mit min −7) haben 500 Bins von −7
  bis 5.1, also Δ = 0.0242 Dekade.
- Alle Linien sind trotzdem auf „Events pro 0.1 Dekade“ skaliert (Dichte · 0.1), damit sie vergleichbar sind;
  die blassen Baender sind auf echte 0.1-Dekaden-Bins zusammengefasst. In der Bildunterschrift erwaehnen.
- Nicht gleich die echten Events pro feinem Bin: das waeren 0.0182/0.1 = 18 % davon (~340 Events pro Bin auf dem Plateau).

## Warum NLO0 bei ξ_c = 1 („≈ 100 GeV“) N_tot nicht erreicht – muss in die Arbeit (18.12.)

Plot `15_12_photon_spectrum_nlo0.png`, Laeufe mit festen 100 GeV (kein Beamspread). Werte aus `15_12_soft_photon_crosscheck_energy.txt`.

- Der Strich „≈ 100 GeV“ ist NLO0(ξ_c = 1) = σ_NLO − R(ξ_c = 1) = σ_NLO − **0.561 µb** → bei 700 M **~15,000 Events unter N_tot**.
- **Grund:** NLO0(ξ_c = 1) enthaelt alle reellen Photonen bis ξ_max (E_γ bis 99.89 GeV), aber nur in **Eikonal-Naeherung**
  (0.692 µb pro Dekade, s. „NLO0 enthaelt einen weichen reellen Anteil“). Das echte Spektrum ist bei harten Photonen groesser.
  Der Ueberschuss steckt in R(ξ_c = 1) und fehlt deshalb im E_γ = 0-Bin.
- **Zerlegung (Abschaetzung, ξ ↔ E_γ fuer Vorwaertsphotonen):** echtes Spektrum pro Dekade aus den Photon-Cut-Laeufen minus Eikonal 0.692 µb:

| Dekade E_γ^lab | echt [µb] | − Eikonal [µb] | Ueberschuss [µb] |
|---|---|---|---|
| 1 eV – 100 MeV | 0.688–0.700 | 0.692 | ~0 (Statistik) |
| 0.1 – 1 GeV | 0.720 | 0.692 | +0.028 (+4 %) |
| 1 – 10 GeV | 1.087 | 0.692 | +0.395 (+57 %) |
| 10 – 100 GeV | 0.829 | 0.692 | +0.137 |
| **Summe** | | | **0.560** ≈ R(ξ_c = 1) = 0.561 |

- **Die Luecke sind also nicht „Events mit einem 100-GeV-Photon“**, sondern der Fehler der Soft-Naeherung bei harten Photonen
  (vor allem 1–10 GeV). Gleich gesagt: R(ξ_c = 1) = ∫ [echt − eikonal] ueber alle Photonenergien.
- **Harte Photonen gibt es trotzdem wirklich** (Myon-Bremsstrahlung, Photon fast kollinear zum Myon): R(E_γ > 10 GeV) = 0.829 µb
  → bei 700 M ~22,000 Events mit E_γ > 10 GeV. Deshalb erreicht auch der hoechste Photon-Cut (10 GeV) N_tot nicht; das graue Stueck
  im Plot sind diese Photonen, die bei jedem Cut im Spektrum bleiben.
- Allgemein: Der Strich NLO0(ξ_c) und der Photon-Cut-Balken bei derselben Energie liegen gleich hoch, solange die Energie im eikonalen
  Bereich (≤ ~100 MeV) liegt; darueber liegt NLO0 tiefer (bei 10 GeV ↔ ξ_c = 0.1: 0.43 µb).

## Cross-Check auf gemeinsamer Energieachse: wo sich die Linien „treffen“ (Plot `15_12_soft_photon_crosscheck_energy.png`, 15.12.)

Plot: x = Grenzenergie (Photon-Cut ε, bzw. ξ_c · 100.5 GeV fuer Vorwaertsphotonen), y = absolute Werte
R(E_γ > ε), R(ξ_c), NLO0(ξ_c) − σ_NLO, (NLO0 + R)(ξ_c) − σ_NLO.

- **Im Plot kreuzt sich nichts.** Rosa (R(E_γ > ε)) und Orange (R(ξ_c)) liegen ueber den ganzen Bereich aufeinander,
  Blau ist das Spiegelbild (Summe = 0). Das ist die Aussage: Photon-Cut und FKS-Grenze sind im weichen Bereich dieselbe
  Funktion der Energie, gleiche Steigung **und** gleicher Achsenabschnitt.
- **Verlaengert** treffen sich alle drei bei y = 0 rechts ausserhalb des Plots (Fits 15.12.):
  - R(ξ_c): 0.561 µb bei ξ_c = 1, Steigung −0.6928 µb/Dekade → null bei ξ_c ≈ 6.5 ≙ ~650 GeV.
  - Photon-Cut: 3.330 µb bei 10 MeV, Steigung −0.6924 → null bei ~640 GeV (gleich im Rahmen der Fehler).
  - NLO0(ξ_c) − σ_NLO = −R(ξ_c) → gleiche Stelle.
- **Physikalisch bedeutungslos:** ξ_c ≤ 1 (ξ_max = 0.994), maximale Photonenergie 99.89 GeV → 650 GeV liegt ausserhalb
  des Phasenraums. Der Punkt ist nur die Bezugsskala des weichen Logarithmus: R ≈ 0.69 µb · log₁₀(E₀/E_b) mit
  E₀ ≈ 650 GeV.
- **R(ξ_c = 1) = +0.56 µb ist keine physikalische Groesse**, sondern der Anteil, den das FKS-Schema bei ξ_c = 1 dem
  R-Teil zuschiebt. Messbar ist nur NLO0 + R (flach).
- Erwartung fuer die neuen Cut-Laeufe (100 MeV–10 GeV): die Photon-Cut-Punkte weichen dort von der Geraden ab (Hoecker
  im Spektrum, die Gerade ist nur Extrapolation); die echte Photon-Cut-Kurve erreicht null erst bei ~100 GeV, wo es
  keine Photonen mehr gibt. R(ξ_c) bleibt per Konstruktion linear in log ξ_c.
- Missverstaendnis, das man leicht hat (Maria 15.12.): die Linien „muessen sich treffen“ – nein, sie liegen aufeinander;
  ein Schnittpunkt existiert nur in der unphysikalischen Extrapolation.

## Photon-Winkelverteilung: warum das Maximum bei ~1.27 mrad und nicht bei 1/γ liegt (Plots `15_12_photon_angle_*.png`, 15.12.)

Groessen (Lab, Userfile): θ_γμ = Winkel Photon – z-Achse = einlaufendes Myon (McMule `PSX3_FKS`: p1 = (0,0,+p,E),
Boost ins Protonruhesystem entlang z), θ_γμ' = Winkel Photon – auslaufendes Myon (`ql3`).
Geplottet wird dσ/dlog₁₀θ (log-Achse, weil die Verteilung ueber ~3 Dekaden geht).

- **1/γ_μ = m_μ/E_μ = 1.06 mrad ist die Breite des Abstrahlkegels, nicht automatisch die Lage des Maximums.**
- Schritt 1 – ein einzelnes Teilchen (nur Erzeugung oder nur Vernichtung): dN/dΩ ∝ θ²/(θ²+γ⁻²)², Loch genau nach vorne
  („dead cone“), Maximum pro Raumwinkel bei θ = 1/γ. Das ist das Lehrbuchbild.
- Schritt 2 – unser Fall: dasselbe Myon kommt rein und geht raus, nur um θ_s abgelenkt (Median 0.25 mrad < 1/γ).
  Eikonalfaktor −J² = 2p·p'/((p·k)(p'·k)) − m²/(p·k)² − m²/(p'·k)²; fuer θ_s = 0 waere J = 0 (keine Ablenkung, keine
  Strahlung). Fuer kleines θ_s (azimutgemittelt, numerisch auf 0.15 % geprueft):
  dN/dΩ ∝ (1 + γ⁴θ⁴)/(1 + γ²θ²)⁴ → **kein Loch nach vorne**, flach bis ~1/γ, danach Abfall ∝ θ⁻⁶ … θ⁻⁴.
  McMule bestaetigt das (dσ/dΩ relativ, 0.1 keV-Lauf): 0.51 / 0.49 / 0.31 / 0.11 / 0.03 bei 0.05 / 0.2 / 0.5 / 1.06 / 2 mrad.
- Schritt 3 – Plot pro log θ: Anzahl im Ring ∝ dN/dΩ · θ² → dN/dlogθ ∝ γ²θ²(1+γ⁴θ⁴)/(1+γ²θ²)⁴.
  Diese Funktion ist **exakt symmetrisch in log θ um θ = 1/γ** (x → 1/x mit x = γ²θ²) und hat dort ihr Maximum.
  Sie ist oben aber extrem flach: zwischen 0.7/γ und 1.4/γ (0.74–1.48 mrad) aendert sie sich nur um ~1.5 %.
- Schritt 4 – Mischung der Streuwinkel: groessere Ablenkung → breiterer Kegel. Anteile der weichen Photonen
  (0.1 keV–10 MeV) und Maxima pro Gruppe (Eikonalrechnung, θ_s-Gewichte aus McMule): θ_s < 0.3 mrad 54 % (~0.9–1.05 mrad,
  flache Spitze), 0.3–1 mrad 27 %, 1–2 mrad 12 % (1.30 mrad), 2–4 mrad 7 % (2.05 mrad). Die ~20 % stark gestreuten
  Ereignisse kippen die flache Spitze nach rechts → **Maximum 1.27 mrad, Mittel ⟨θ⟩ = 1.20 mrad**.
- **Verifikation:** Eikonalvorhersage (nur Myon-Abstrahlung, Proton vernachlaessigt), gewichtet mit der
  McMule-θ_s-Verteilung der weichen Photonen, vs. McMule-Slice 0.1 keV–10 MeV: Maximum 1.30 vs 1.27 mrad,
  ⟨log₁₀θ⟩ −2.923 vs −2.921, max. Abweichung ~1 % der Peakhoehe (beide Winkel). Kurve ist jetzt im Plot
  („soft-photon limit (eikonal)“).
- **θ_γμ vs θ_γμ':** Eikonalfaktor symmetrisch in p ↔ p' → fuer weiche Photonen identische Verteilungen (beide ⟨θ⟩ 1.20 mrad).
  Unterschied nur durch Photonen > 10 MeV: zur z-Achse ⟨θ⟩ 1.199 mrad (wie weich), zum auslaufenden Myon 1.339 mrad.
  Da jede kumulative Kurve (E > ε) diese harten Photonen enthaelt, liegen die McMule-Kurven im θ_γμ'-Panel leicht rechts
  von der Eikonalkurve. Ursache der Verschiebung bei harten Photonen noch offen → mit 100 MeV–10 GeV-Laeufen pruefen.
- **Form unabhaengig von ε im weichen Bereich:** alle Dekaden-Slices (0.1 keV … 10 MeV) haben im Rahmen der Fehler
  dieselbe Form (⟨θ⟩ 1.19–1.22 mrad, Fehler ~0.5–1 %); Flaechen wachsen um ~0.69 µb pro Dekade.
  → Die Wahl von ε aendert nur die Normierung, nicht die Richtung der Photonen.
- Literatur fuer die Arbeit (selbst pruefen): Eikonalfaktor/soft bremsstrahlung Peskin & Schroeder Kap. 6.1;
  relativistische Abstrahlung, Kegel ~1/γ: Jackson Kap. 14.
- Skript: `Code/plot_photon_angle_cuts.py` (Eikonalrechnung eingebaut).

## Harte Photonen (> 10 MeV) in den Winkelverteilungen: schmaler und relativ zu μ' verschoben (15.12.)

Ausgangsfrage (Maria): Warum liegen im normierten log-Plot alle McMule-Kurven ueber der Eikonalkurve, warum werden sie
mit hoeherem Photon-Cut spitzer, und warum weichen sie im θ_γμ'-Panel staerker ab?

- **Jede Kurve „E_γ > ε“ ist eine Mischung**: immer dieselben 3.33 µb Photonen > 10 MeV plus die weichen Photonen
  zwischen ε und 10 MeV. Anteil harter Photonen: 100 % (Cut 10 MeV), 83 % (1 MeV), 49 % (0.1 keV).
- **Breite** (Standardabweichung von log₁₀θ, aus den McMule-Histogrammen; weiche Slices = Differenz zweier Cut-Laeufe):

  | Photonen | ⟨θ_γμ⟩ | Breite θ_γμ | ⟨θ_γμ'⟩ | Breite θ_γμ' |
  |---|---|---|---|---|
  | > 10 MeV (hart) | 1.199 mrad | 0.419 dec | 1.339 mrad | 0.415 dec |
  | jede weiche Dekade 0.1 keV … 10 MeV | 1.19–1.22 mrad | 0.432–0.435 dec | 1.19–1.21 mrad | 0.431–0.435 dec |

- **Harte Photonen sind ~3 % schmaler verteilt** (beide Winkel) → bei Flaeche 1 hoeherer Peak. Je hoeher der Cut, desto
  groesser der harte Anteil → Kurve spitzer. Die Eikonalkurve beschreibt nur weiche Photonen → breiteste, niedrigste Kurve.
  Ursache der schmaleren Verteilung: **noch offen**.
- **Relativ zum auslaufenden Myon (θ_γμ') liegen harte Photonen weiter aussen** (⟨θ⟩ 1.34 statt 1.20 mrad), relativ zum
  einlaufenden Myon (z-Achse) nicht. Deshalb liegen im θ_γμ'-Panel alle kumulativen Kurven sichtbar rechts der Eikonalkurve
  (die 0.1 keV-Kurve enthaelt noch 49 % harte Photonen); der reine weiche Slice stimmt mit der Eikonalkurve auf ~1 % ueberein.
- **Die Eikonalkurve gilt fuer beide Panels**: der Eikonalfaktor ist symmetrisch in p ↔ p'; explizit nachgerechnet
  (Winkel um die p'-Achse statt um z): Unterschied ≤ 5·10⁻¹⁰ relativ (θ_s = 0.1, 1, 3 mrad).
- **Hypothese (ungeprueft)** fuer die Verschiebung zu μ': nach einem harten Photon hat das auslaufende Myon weniger Energie
  E', sein Abstrahlkegel ~m_μ/E' ist breiter; das einlaufende Myon hat immer volle 100 GeV.
  → Test mit den Cut-Laeufen 100 MeV / 1 GeV / 10 GeV: ⟨θ_γμ'⟩ sollte mit dem Cut wachsen, ⟨θ_γμ⟩ nicht.
- Konsequenz fuer ε: keine – alle weichen Dekaden haben dieselbe Form; der Effekt kommt allein von Photonen > 10 MeV.

## Neue Cut-Laeufe 100 MeV / 1 GeV / 10 GeV / 10 eV / 1 eV: Ergebnisse (16.12., Claude ueber Nacht)

Alle 6 neuen Cut-Laeufe (inkl. Kontrolllauf ξ_c = 0.001) fertig, VEGAS χ²/it 0.80–1.19 (alle 12 Cut-Laeufe).
Plots in `15_12_soft_photon/` neu erzeugt.

**1. Photon-Cut-Gerade (Plot `15_12_soft_photon_crosscheck_energy.png`)**

| ε | R(E_γ > ε) [µb] | Gerade (Fit ε ≤ 10 MeV) | Abweichung |
|---|---|---|---|
| 10 GeV | 0.829 | 1.255 | −0.43 µb (−34 %) |
| 1 GeV | 1.917 | 1.947 | −0.030 µb (−1.6 %, 15 σ) |
| 100 MeV | 2.636 | 2.639 | −1.2 σ |

- Der weiche Logarithmus (−0.692 µb/Dekade) gilt bis **ε ≈ 100 MeV**; ab 1 GeV faellt R unter die Gerade, bei 10 GeV
  deutlich (Naehe Endpunkt 99.89 GeV) – wie erwartet (s. Abschnitt „Cross-Check auf gemeinsamer Energieachse“).
- Neue weiche Punkte 10 eV und 1 eV liegen auf der Geraden (Pulls +0.5, −1.1). Fit (8 Punkte 1 eV–10 MeV):
  Steigung −0.69205 ± 0.00035 µb/Dekade, χ²/ndf = 11.6/6 (p = 0.07); groesster Pull +2.5 beim 10 keV-Lauf (der Lauf mit
  den Hochgewicht-Ereignissen, s. Einzelbin-Ausreisser).
- Kontrolllauf R(E > 1 MeV, ξ_c = 0.001) = 4.02450 ± 0.00214 µb vs. ξ_c = 1: 4.02268 ± 0.00214 µb → 0.6 σ, konsistent
  (der Photon-Cut macht das Ergebnis ξ_c-unabhaengig).

**2. Hypothese „Myon nach hartem Photon hat breiteren Kegel“: so nicht bestaetigt**

Slices = Differenz benachbarter Cut-Laeufe; ⟨θ⟩ = 10^⟨log₁₀θ⟩, Breite = Standardabweichung von log₁₀θ:

| Photonen | Flaeche [µb] | ⟨θ_γμ⟩ [mrad] | Breite | ⟨θ_γμ'⟩ [mrad] | Breite |
|---|---|---|---|---|---|
| > 10 GeV | 0.830 | 0.957 ± 0.001 | 0.387 | 1.398 ± 0.002 | 0.385 |
| 1–10 GeV | 1.093 | 1.361 ± 0.004 | 0.395 | 1.431 ± 0.012 | 0.396 |
| 0.1–1 GeV | 0.717 | 1.274 ± 0.007 | 0.453 | 1.271 ± 0.018 | 0.448 |
| 10–100 MeV | 0.692 | 1.208 ± 0.006 | 0.436 | 1.208 ± 0.006 | 0.436 |
| weiche Dekaden 1 eV … 10 MeV | je ~0.69 | 1.19–1.22 | 0.431–0.434 | 1.19–1.21 | 0.431–0.435 |

- **10–100 MeV ist noch voellig „weich“** (gleiche Form wie alle weichen Dekaden). Abweichungen erst ab ~100 MeV.
- ⟨θ_γμ'⟩ waechst zwar mit der Photonenergie (1.21 → 1.27 → 1.43 → 1.40 mrad), aber **⟨θ_γμ⟩ aendert sich ebenfalls**
  (1.21 → 1.27 → 1.36 → **0.96** mrad). Die Vorhersage „θ_γμ bleibt gleich“ ist damit widerlegt.
- Die fruehere Zahl „> 10 MeV: ⟨θ_γμ⟩ = 1.199 mrad (wie weich)“ war Zufall der Mittelung: die Slices liegen ober- und
  unterhalb und mitteln sich auf ~1.2 mrad.
- Groessenordnung spricht auch gegen m/E' allein: fuer E_γ = 1–10 GeV ist E' ≥ 90 GeV, der Kegel m/E' also hoechstens
  ~10 % breiter; beobachtet sind +18 % in ⟨θ_γμ'⟩.
- Breite: 0.1–1 GeV **breiter** (0.45), ab 1 GeV **schmaler** (0.39) als weich (0.43).
- Ursache: **offen.** Fuer Photonen > 10 GeV liegt das Photon naeher an der Strahlachse als am auslaufenden Myon
  (0.96 vs 1.40 mrad). Nicht geprueft, nur Kandidaten fuer eine spaetere Untersuchung: Abstrahlung vom einlaufenden vs.
  auslaufenden Myon ist bei harten Photonen nicht mehr symmetrisch; Rueckstoss des harten Photons auf das Myon; Schnitt
  auf den Myonwinkel (0.0316–4 mrad).
- **Konsequenz fuer ε: weiterhin keine** – alles unterhalb ~100 MeV hat dieselbe Winkelform.
- Eikonal-Gewichtung im Skript korrigiert: Gewicht jetzt fest aus dem weichen Slice (niedrigster Cut − 10 MeV);
  vorher „niedrigster − hoechster Cut“, was mit dem neuen 10 GeV-Lauf harte Photonen eingemischt haette.
  Vorhersage unveraendert (⟨log₁₀θ⟩ −2.9206, Maximum 1.296 mrad).

## Warum die Winkelverteilung weicher Photonen breiter ist als 1/γ – die „Mischung“ begruendet, und ab wann „weich“ (16.12.)

Frage (Maria): „Es ist erklaert, weil der Plot es zeigt? Das ist keine Begruendung.“ – Richtig, der Plot ist nur die
**Pruefung**. Die **Begruendung** ist die folgende Physik; der Plot zeigt, dass sie quantitativ reicht.

**Die schwarze Kurve – wozu?** Unabhaengige Kontrolle: Winkelverteilung weicher Photonen aus der Lehrbuchformel
(Eikonalfaktor), nicht aus McMule. Einziger McMule-Input ist die Verteilung der Myon-Streuwinkel θ_s. Stimmt sie, dann
(a) rechnet McMule richtig und (b) ist die Lage des Maximums Physik und kein Fehler.

**Begruendung in drei Schritten** (alle Zahlen aus der Eikonalformel, `eikonal_pattern` im Skript, 16.12.):

1. **Ein Myon, das nicht abgelenkt wird, strahlt gar nicht.** Strahlung entsteht, weil sich die Bewegungsrichtung des
   Myons aendert (Ablenkung um θ_s). Fuer θ_s → 0 ist der Eikonalfaktor null. Fuer kleine Ablenkung waechst die gesamte
   Abstrahlung ∝ θ_s² (numerisch: konstant auf < 2 % bis θ_s = 0.3 mrad), danach langsamer.
   → Stark gestreute Ereignisse strahlen viel mehr; deshalb gewichtet man mit der θ_s-Verteilung **der R-Ereignisse**
   (Histogramm `th3`), nicht der Born-Ereignisse.
2. **Die Form haengt von θ_s im Vergleich zu 1/γ = 1.06 mrad ab.** Es strahlen das einlaufende Myon (Richtung z) und
   das auslaufende Myon (Richtung p', um θ_s gekippt), jeweils in einen Kegel der Breite ~1/γ.
   - θ_s ≪ 1/γ: beide Kegel liegen praktisch aufeinander → ein einziger Kegel um z, pro log θ symmetrisch um 1/γ,
     Maximum bei ~1/γ, Spitze extrem flach (±1.5 % zwischen 0.7/γ und 1.4/γ).
   - θ_s ≫ 1/γ: zwei getrennte Kegel. Von z aus gesehen liegt der Kegel um p' bei θ ≈ θ_s (ueber den Azimut
     verschmiert). Beispiel θ_s = 4 mrad: pro Raumwinkel Maximum bei ~1 mrad (Kegel um z, mit Loch nach vorne:
     bei 0.1 mrad nur 23 %), pro log θ dominiert aber der aeussere Teil (Faktor θ²) → Maximum bei 3.25 mrad.
   - Maxima dN/dlog₁₀θ fuer festes θ_s: 0.05 → 0.98, 0.3 → 0.88, 1 → 1.05, 2 → 1.62, 4 → 3.25, 8 → 7.2 mrad.
3. **Die Mischung:** McMule (weiche Photonen) hat 54 % der Abstrahlung bei θ_s < 0.3 mrad, 27 % bei 0.3–1 mrad,
   12 % bei 1–2 mrad, 7 % bei 2–4 mrad. Die ~20 % mit θ_s > 1/γ liegen weiter aussen (Maxima 1.3–2 mrad und mehr).
   Weil die Spitze des Hauptanteils so flach ist, reicht diese Beimischung, um das Maximum auf **1.27–1.30 mrad** zu
   schieben und die Verteilung nach rechts zu verbreitern.
   **Pruefung:** genau diese Rechnung (gewichtet mit der McMule-θ_s-Verteilung) ergibt Maximum 1.30 vs. McMule
   1.27 mrad, ⟨log₁₀θ⟩ −2.923 vs. −2.921, Abweichung ≤ ~1 %.

**Was geklaert ist und was offen**

| | Status |
|---|---|
| Weiche Photonen (≲ 100 MeV): Maximum bei 1.27 statt 1.06 mrad, Breite | **geklaert** (Schritte 1–3, Eikonal = McMule auf 1 %) |
| Weiche Photonen: Form unabhaengig von der Energie (1 eV … 100 MeV) | **geklaert**: Eikonalfaktor haengt nicht von E_γ ab, nur von der Richtung |
| Harte Photonen (≳ 100 MeV): andere Breite und Lage, θ_γμ ≠ θ_γμ' | **offen** (Hypothese m/E' widerlegt, s. vorheriger Abschnitt); Eikonalformel gilt dort nicht |

**Ab wann ist ein Photon „weich“?**

- **Theorie: kein fester Wert.** „Weich“ ist ein Grenzfall (E_γ → 0). Die Eikonalformel ist der fuehrende Term einer
  Entwicklung in der Photonenergie; die Korrekturen sind um E_γ relativ zu den Energieskalen des Prozesses unterdrueckt.
  Bedingung: das Photon aendert die Kinematik des Myons nicht merklich, hier also E_γ ≪ E_μ = 100 GeV.
  Wo man die Grenze zieht, haengt davon ab, **welche Genauigkeit** man braucht.
  (Welche Skala genau die Korrekturen bestimmt, ist hier nicht sauber hergeleitet; E_γ/E_μ ist eine Abschaetzung.)
- Dasselbe sieht man an McMule: die FKS-Grenze ξ_c zwischen „weich“ und „hart“ ist **frei waehlbar**, das Ergebnis
  NLO0 + R haengt nicht davon ab (gemessen: Steigung −0.0006 ± 0.0009 µb/Dekade). Gaebe es eine physikalische Grenze,
  waere ξ_c nicht beliebig.
- Der Photon-Cut ε ist **keine** Definition von „weich“, sondern eine Schwelle (Detektor/Analyse).
- **Empirisch fuer unsere Kinematik** (E_μ = 100 GeV), aus den Cut-Laeufen:
  - Winkelform: bis 10–100 MeV identisch mit der Eikonalform, ab 0.1–1 GeV nicht mehr.
  - Wirkungsquerschnitt auf der log-Geraden: 100 MeV ja (−1.2 σ), 1 GeV −1.6 %, 10 GeV −34 %.
  - → **weich ≈ E_γ ≲ 100 MeV ≈ 10⁻³ E_μ** (bei unserer statistischen Genauigkeit von ~0.1 %).
  - Passt grob zu Korrekturen ~E_γ/E_μ (1 GeV = 1 % von E_μ → 1.6 % Abweichung), nicht genau geprueft.
- Konsequenz: alle ε-Kandidaten (eV … MeV) liegen tief im weichen Bereich.

## AMBER-Kinematik mit Strahldatei: Wirkungsquerschnitt, χ², Photonrate (16.12.)

Lauf `evtgen_15_12_AMBERkin_beamfile_xi0001_NLO0R` (Userfile `userfile_AMBER_kinematic_beamfile.f95`: E_beam aus der
Strahldatei, θ_μ = 0.316–2 mrad, ξ_c = 0.001), fertig 16.12. ~14:55.

| Lauf | σ_NLO [µb] | χ²/it NLO0 | χ²/it R |
|---|---|---|---|
| AMBER-Kinematik + Strahldatei, ξ_c = 0.001 (neu) | **255.4825 ± 0.0003** | **18.7** | 1.14 |
| AMBER-Kinematik, 100 GeV fest, ξ_c = 1 (`evtgen_25_11_AMBER_kinematic_NLO0corrected`) | 254.1358 ± 0.0002 | 64,321 | 0.96 |
| volle Kinematik + Strahldatei, ξ_c = 0.001 (`evtgen_07_12_beamfile_xi0001_NLO0R`) | 26,344.497 ± 0.009 | 0.71 | 1.06 |
| volle Kinematik, 100 GeV fest, ξ_c = 0.001 (`evtgen_03_12_xi0001_NLO0R`) | 26,207.264 ± 0.001 | 0.91 | 1.00 |

- **Strahldatei erhoeht σ um ~0.52 %** (in beiden Kinematiken gleich: 255.48/254.14 und 26344.5/26207.3).
- **χ² in AMBER-Kinematik: von 64,000 auf 18.7**, aber immer noch > 1 → der angegebene Fehler ist ~√18.7 ≈ 4× zu klein.
  Selbst ×4 bleibt er bei ~5·10⁻⁶ relativ, fuer uns unerheblich. Volle Kinematik hat χ² ~1, das Problem kommt also vom
  Winkelschnitt 0.316–2 mrad. Warum die Strahldatei hilft: **ungeprueft** – Vermutung: mit fester Strahlenergie ist der
  Winkelschnitt eine scharfe Kante im Integrationsgebiet, mit Energieverteilung wird sie verschmiert.
  (Zwei Dinge haben sich gleichzeitig geaendert, Strahldatei und ξ_c; einzeln nicht getrennt.)
- **Photonrate im AMBER-Fenster ist ~40× hoeher als in der vollen Kinematik** (aus dem `logEph`-Histogramm von R;
  oberhalb ~100 MeV physikalisch, da ξ_c = 0.001 ≙ ~100 MeV; Kontrolle volle Kinematik: R(E > 1 GeV) = 1.9154 µb vs.
  Cut-Lauf 1.9166 µb):

  | Photonen | AMBER-Kinematik | volle Kinematik |
  |---|---|---|
  | > 100 MeV | 0.968 µb = **38 pro 10⁴ Events** | 2.63 µb = 1.0 pro 10⁴ |
  | > 1 GeV | 0.704 µb = 28 pro 10⁴ | 1.91 µb = 0.73 pro 10⁴ |
  | > 10 GeV | 0.418 µb = 16 pro 10⁴ | 0.82 µb = 0.31 pro 10⁴ |
  | pro Dekade (0.1–1 GeV) | 0.264 µb = 10 pro 10⁴ | 0.72 µb = 0.27 pro 10⁴ |

  Grund (passt zum Eikonal-Abschnitt oben): ein Myon strahlt umso mehr, je staerker es abgelenkt wird (∝ θ_s² unter
  1/γ = 1.06 mrad). Die volle Kinematik ist von winzigen Ablenkungen (< 0.3 mrad, kaum Strahlung) dominiert; das
  AMBER-Fenster beginnt erst bei 0.316 mrad.
  **Extrapolation (nicht gerechnet):** wenn die Dekaden unter 100 MeV wie in der vollen Kinematik flach weitergehen,
  haette im AMBER-Fenster ~1 von 170 Events (~60 pro 10⁴) ein Photon > 1 MeV.
- **Korrektur zum Meeting 16.12.:** „1.5 pro 10⁴ Events mit Photon > 1 MeV“ gilt fuer die **volle** Kinematik
  (0.03–4 mrad, das generierte Sample). Fuer Events **im Messfenster** (0.316–2 mrad) ist der Anteil ~40× groesser.
- **Gesamtkorrektur (NLO − LO)/LO in AMBER-Kinematik, 100 GeV fest: +1.27 %** (volle Kinematik: +0.48 %).
  Kein direkter LO-Lauf in AMBER-Kinematik; LO indirekt aus dem alten Lauf `evtgen_14_11_xi1_AMBER_kinematic`
  (NLO0 noch ohne A): LO = NLO0_alt − F = 251.0137 − 0.0721 = 250.94 µb. Relation in voller Kinematik geprueft
  (`evtgen_18_11_complete`, dort LO direkt): NLO0_alt − F − LO = 0.0017 µb (7·10⁻⁸ relativ).
  Kontrolle: LO + A + F + R(ξ_c=1) = 254.1357 vs. σ_NLO = 254.1358 µb.
  Aufteilung: A (vermutlich Vakuumpolarisation) 2.946 µb = 1.17 %, F 0.03 %, R(ξ_c = 1) 0.07 % (F + R zusammen ~0.1 %).
  Groesser als in voller Kinematik, weil das AMBER-Fenster bei groesserem Q² liegt (Vakuumpolarisation waechst mit Q²).
  χ² der alten Pieces A/F/NLO0 ist riesig (7,000–40,000), die Fehler sind dort unzuverlaessig; selbst 200× groessere
  Fehler (~6·10⁻⁴ µb) aendern die 1.27 % nicht.
- **ξ_c aendert die Gesamtkorrektur nicht** (LO haengt nicht von ξ_c ab, NLO0 + R ist flach in ξ_c: Steigung
  −0.0006 ± 0.0009 µb/Dekade). Nur die Aufteilung zwischen NLO0 und R verschiebt sich.
- **Strahldatei:** σ_NLO steigt um 0.53 %. Ob LO um genauso viel steigt (dann bliebe die Korrektur gleich), ist **nicht
  gerechnet** – dafuer braeuchte es einen LO-Lauf mit Strahldatei in AMBER-Kinematik.

## ξ_c-Scan komplett: NLO0 + R ist von ξ_c = 1 bis 10⁻¹¹ flach (16.12. abends)

Laeufe `evtgen_15_12_xi*_NLO0R` (volle Kinematik 0.0316–4 mrad, 100 GeV fest), dazu ξ_c = 1, 0.1, 0.001 aus den
aelteren Laeufen; ξ_c = 10⁻⁵, 10⁻⁸, 10⁻¹⁰, 10⁻¹¹ fertig 16.12. 20:11. Werte aus `Code/plot_soft_photon_crosscheck_energy.py`.

| ξ_c | R [µb] | NLO0 + R − σ_NLO [µb] | χ²/it NLO0 | χ²/it R |
|---|---|---|---|---|
| 1 | 0.56094 | 0.00000 ± 0.00192 (Referenz) | | |
| 10⁻⁵ | 4.01958 | −0.00337 ± 0.00190 | 1.061 | 0.827 |
| 10⁻⁸ | 6.10135 | +0.00188 ± 0.00198 | 1.143 | 0.994 |
| 10⁻¹⁰ | 7.48559 | +0.00292 ± 0.00207 | 0.908 | 1.097 |
| 10⁻¹¹ | 8.17853 | +0.00317 ± 0.00218 | 0.888 | 1.108 |

(Die uebrigen ξ_c-Werte stehen in der Tabelle der Zusammenfassung vom 16.12. / im Plot.)

- **Summe flach:** Fit ueber alle 12 Punkte: Steigung −0.00009 ± 0.00017 µb/Dekade, χ²/ndf 8.79/10.
  Alle Summen innerhalb ±0.0034 µb um σ_NLO = 26207.262 µb (~1.3·10⁻⁷ relativ).
- **Steigungen:** R(ξ_c) −0.69234 ± 0.00012 (χ²/ndf 12.6/10), NLO0 +0.69226 ± 0.00012 (χ²/ndf 1.31/10) µb/Dekade –
  heben sich auf, wie von FKS verlangt.
- ⚠️ **Korrektur 18.12.:** Fehler und Pulls in diesem Abschnitt waren mit dem Fehler von σ_NLO aufgeblaeht (s. „Was ist ein Pull?“);
  richtig: Summe flach mit −0.00007 ± 0.00012 µb/Dekade, χ²/ndf 17.4/10, Pull bei ξ_c = 10⁻⁵ **−3.3 σ** (NLO0 −2.0, R −2.8).
- **ξ_c = 10⁻⁵ (Vorschlag ε = 1 MeV):** Summe −1.8 σ gegenueber σ_NLO, der groesste der 12 Punkte; das kommt aus R (4.01958 gegen
  ~4.0227 erwartet aus den Nachbarn, ~−2.4 σ). Bei 12 Punkten ist ein Pull dieser Groesse normal, und χ²/it beider Teile
  ist unauffaellig. Der unabhaengige Kontrolllauf R(E_γ > 1 MeV, ξ_c = 0.001) = 4.02450 und der Photon-Cut-Wert
  4.02268 µb bei 1 MeV liegen auf der Geraden. → ξ_c = 10⁻⁵ ist sauber.
- **Folgerung:** McMule rechnet bis ξ_c = 10⁻¹¹ (E_γ ~ 1 eV) numerisch stabil. Fuer die Wahl von ε/ξ_c gibt es damit keine
  numerische Einschraenkung; die Wahl ist rein physikalisch (Detektorschwelle, Photon-Cut-Variante B).

## NLO0 enthaelt einen weichen reellen Anteil – muss in die Arbeit (18.12.)

> **Key Point (Maria 18.12.):** Alles mit Photon (E_γ > 0) – Energiespektrum, Winkelverteilung, R(E_γ > ε) – ist **unabhaengig von ξ_c**,
> auch die echten Photonen unter ξ_c. ξ_c aendert nur (a) das Gewicht der NLO0-Events (analytischer Eikonal-Teil bis ξ_c) und
> (b) die Zahl der Gegen-Events. Beides liegt bei E_γ = 0 mit Born-Kinematik; die Summe ist ξ_c-unabhaengig. Je nach Fall heben sich
> die Gegen-Events direkt mit ihren echten Photon-Events unter ξ_c auf (ξ_c passt), mit dem **groesseren** NLO0-Gewicht (ξ_c zu gross),
> oder es fehlen Gegen-Events und NLO0 ist entsprechend **kleiner**, aufgefuellt durch die echten Photonen zwischen ξ_c und ε (ξ_c zu klein).

- **Im Code nachgesehen:** `mp2mpF` (= NLO0) in `mcmule-event-generator/src/integrands.f95` (Z. 1421–1428) setzt das Schleifen-Matrixelement
  `mp2mpl`, das Born-Matrixelement `mp2mp` und `xieik = xinormcut·(1 − (m_e+m_μ)²/s)`. `pre/auto_mat_el.f95` (Z. 156 ff.) addiert dazu
  `ieik_all(xieik, √s, …)` · α/(2π) · Born = das **analytisch integrierte Eikonal**, also die weichen reellen Photonen von 0 bis ξ_c.
- **Grundlagen**
  - **NLO0(ξ_c)** = Born + virtuelle Loops + **weiche reelle Photonen bis ξ_c**, analytisch in Eikonal-Naeherung (kein Photon im Event,
    Born-Kinematik). Die IR-Pole von Loops und Eikonal heben sich auf.
  - **R(ξ_c)** = echte Photon-Events bei allen Energien (Gewicht = reelles Matrixelement, unabhaengig von ξ_c) + fuer jedes echte Photon
    mit ξ < ξ_c ein **negatives Gegen-Event** (E_γ = 0, Born-Kinematik, aus demselben Phasenraumpunkt). Es zieht ab, was NLO0 analytisch
    schon enthaelt. Echtes Event + Gegen-Event = [f(ξ) − f(0)]/ξ, endlich fuer ξ → 0 → FKS ist numerisch stabil.
  - Gegen-Events heben sich mit allem auf, was **dieselbe Kinematik** hat (gleicher Bin / gleiche CU-Zelle; Observable muss IR-sicher sein):
    mit ihrem echten weichen Photon-Event oder mit dem Eikonal-Teil von NLO0. Im E_γ-Spektrum selbst heben sie sich nicht auf
    (alle im E_γ = 0-Bin).
  - ξ_c verschiebt 0.692 µb pro Dekade zwischen NLO0 und R; die Summe bleibt gleich.
  - **Variante B:** Photon-Sample = R mit E_γ > ε; Rest-Sample = NLO0 + R mit E_γ ≤ ε.
- **Die drei Faelle** (Zahlen bei ε = 1 MeV):

| ξ_c | was passiert | Ausgleich |
|---|---|---|
| **passt** (10⁻⁵ = ε/100.5 GeV) | Gegen-Events und ihre echten Photonen liegen beide im Rest-Sample | R-Anteil im Rest-Sample ≈ 0 (−0.003 µb) |
| **zu gross** (10⁻³) | zusaetzliche Gegen-Events fuer ε … ξ_c im Rest-Sample (R-Anteil −1.383 µb) | NLO0-Gewicht entsprechend groesser (+1.386 µb), gleiche Kinematik → heben sich im Rest-Sample auf |
| **zu klein** (10⁻¹¹) | echte Photonen zwischen ξ_c und ε ohne Gegen-Event bleiben im Rest-Sample (+4.156 µb), fuer den Detektor unsichtbar | NLO0 entsprechend kleiner (−4.152 µb), weil es diese Photonen nicht enthaelt |

  Rest-Sample − σ_NLO: −4.020 (10⁻³), −4.026 (10⁻⁵) µb – gleich innerhalb der Statistik.
- **Was immer gleich bleibt:** Photon-Sample (Beleg: R(E_γ > 1 MeV) = 4.02450 ± 0.00214 µb bei ξ_c = 0.001 gegen 4.02268 ± 0.00214 µb
  bei ξ_c = 1, 0.6 σ), Summe des Rest-Samples (= σ_NLO − R(E_γ > ε)) und σ_NLO. ξ_c verschiebt nur die innere Zusammensetzung des
  Rest-Samples. Ein Mismatch ist **nicht falsch**, solange keine negativen Events verworfen werden.
- **Falsch wird es nur naiv** (NLO0 + R(E_γ > ε), Gegen-Events weggeworfen): ε < ξ_c · 100.5 GeV zaehlt die Photonen dazwischen doppelt,
  ε > ξ_c · 100.5 GeV verliert sie.
- **Warum trotzdem matchen:** weniger Hin-und-her-Rechnen im Rest-Sample, klare Bedeutung der Samples („Photon ueber ε“ / „kein Photon
  ueber ε“). Moegliche Einsparung an negativen Events nach dem Unweighting: vermutlich klein, nicht gemessen (Test waere CU des
  Rest-Samples bei ξ_c = 10⁻³ gegen 10⁻⁵). „Realistischer“ ist das Matching nicht: Die Photonen unter ε gibt es in der Natur auch,
  mit Matching stehen sie nur analytisch (ohne Rueckstoss, ≤ ε/E_μ ~ 10⁻⁵, Abschaetzung) in NLO0 – erlaubt, weil unter der Nachweisschwelle.
- **Warum ε = 1 MeV (ξ_c = 10⁻⁵):** weit unter der Detektorschwelle (~100–200 MeV); im eikonalen Bereich (≤ ~100 MeV), wo das Matching
  aufgeht; numerisch kein Problem (ξ_c-Scan bis 10⁻¹¹ flach).
- (Fruehere Fassung dieses Abschnitts sagte, uebrige Gegen-Events bei zu grossem ξ_c haetten ihren Partner nur im Photon-Sample und
  blieben als negative Events uebrig; korrigiert 18.12.: sie heben sich im Rest-Sample am Eikonal-Teil von NLO0 auf.)
- **Fuer die Arbeit:** Im FKS-Teil erklaeren; Quelle (McMule-FKS-Paper) steht noch nicht in `bibliography.bib` → heraussuchen und pruefen.

## Was ist ein Pull? (Plot `15_12_soft_photon_crosscheck_energy_pulls.png`, 18.12.)

- **Pull = (Messwert − Fit) / Fehler des Punktes.** Einheitenlos: die Abweichung in Vielfachen der eigenen
  Standardabweichung σ des Punktes. Pull 1 heisst: der Punkt liegt genau einen Fehlerbalken neben der Fitgeraden
  (bei den Photon-Cut-Punkten sind das ~0.002 µb).
- **Erwartung, wenn Fit und Fehler stimmen:** die Pulls streuen wie eine Standard-Normalverteilung um 0:
  ~68 % in ±1, ~95 % in ±2, nur ~3 von 1000 ausserhalb ±3.
  - Alle Pulls ≪ 1 → Fehler zu gross angegeben.
  - Viele Pulls > 2 oder ein Trend (z. B. alle Pulls rechts positiv) → Fehler zu klein oder die Gerade beschreibt die Daten nicht.
- **χ² = Summe der Pulls²**, ndf = Anzahl Punkte − 2 Fitparameter; χ²/ndf ≈ 1 heisst: die Punkte liegen so gut auf der Geraden,
  wie es die Statistik erlaubt.
- **Warum die Pulls „gross“ aussehen, obwohl der Fit mit dem Auge perfekt ist:** die y-Achse oben ueberspannt ~17 µb, die Fehler
  sind ~0.002 µb (1/8000 davon). Eine Abweichung von 1 σ ist oben unsichtbar; das Pull-Panel vergroessert genau diese
  Abweichungen auf die Skala der Fehler. Pulls um ±1 sind also nicht „gross“, sondern genau das, was bei korrekten Fehlern
  herauskommen muss.
- **Pulls bewerten keinen Cut:** ein kleiner Pull bei einem ε (z. B. 10 eV) ist Zufall der Statistik dieses Laufs, kein Zeichen,
  dass dieser Cut „besser“ ist.
- **Fehler von σ_NLO nicht zu jedem Punkt addieren:** NLO0(ξ_c) − σ_NLO und (NLO0 + R)(ξ_c) − σ_NLO ziehen von allen Punkten dieselbe Zahl
  ab. Deren Fehler verschiebt alle Punkte gemeinsam und steckt im Achsenabschnitt des Fits, nicht in der Streuung. Bis 18.12. war er im
  Skript zu jedem Punkt addiert: NLO0-Fehler 0.0014 statt 0.0004 µb, deshalb χ²/ndf = 1.3/10 (p = 0.999, verdaechtig gut).
  Merke: ein p sehr nahe 1 heisst fast immer, dass die Fehler zu gross sind.
- **Stand 18.12.** (korrigierte Fehler; Photon-Cut-Fit jetzt 1 eV–100 MeV, 9 Punkte, weil der weiche Logarithmus bis ~100 MeV gilt,
  s. „Neue Cut-Laeufe“): 4 von 45 Pulls ueber 2 σ (erwartet ~2):
  ξ_c = 10⁻⁵: NLO0 −2.0, R −2.8, (NLO0 + R) **−3.3**; Photon-Cut 10 keV +2.6.
  Bei ξ_c = 10⁻⁵ liegen also beide Teile tief. −3.3 σ irgendwo unter 12 Punkten passiert zufaellig in ~1 % der Faelle.
  Ein echter Fehler nur bei 10⁻⁵, aber nicht bei 10⁻⁴ und 10⁻⁶, ist physikalisch unplausibel (FKS-Summe sonst ueber 11 Dekaden flach);
  pruefen liesse es sich mit einer Wiederholung von ξ_c = 10⁻⁵ mit anderem Seed (noch nicht gemacht).

| Fit | Steigung [µb/Dekade] | χ²/ndf | p |
|---|---|---|---|
| R(E_γ > ε), 1 eV–100 MeV | −0.69222 ± 0.00029 | 12.4/7 | 0.09 |
| R(ξ_c) | −0.69234 ± 0.00012 | 12.6/10 | 0.25 |
| NLO0(ξ_c) − σ_NLO | +0.69226 ± 0.00004 | 13.8/10 | 0.18 |
| (NLO0 + R)(ξ_c) − σ_NLO | −0.00007 ± 0.00012 | 17.4/10 | 0.07 |

## `EVENT_DISTANCE`: warum eine Untergrenze E₀ im log E_γ-Term?

- Ohne Photon (NLO0, Gegen-Events) ist E_γ = 0 → log = −∞: NaN in der Distanz oder (mit Ersatzwert −99) ~100 Dekaden Abstand zu jedem Photon-Event.
  Dann koennen weiche Photon-Events (positiv, gross) nie mit ihren Gegen-Events (negativ, gross) verrechnet werden – genau dafuer ist das Resampling da.
- Ausserdem waeren 1-eV- und 1-keV-Photonen 3 Dekaden auseinander, obwohl beide unsichtbar sind.
- E₀ = ε heisst: darunter zaehlt ein Photon wie kein Photon. Reine Absicherung, macht nichts schlechter.

## TGEANT: Zeitfenster, Absorber und TPC (verifiziert im Code)

- `settings_Mary_root.xml`: `beamFlux` 0.002/ns (2 MHz), `timeGate` 104280 ns, `saveHitsOutsideTimeWindow` false, `timeWindowToSaveHits` 1000 ns.
- **TPC ist vom ±1-µs-Hit-Fenster ausgenommen:** `TGEANT/src/simulation/general/src/T4SensitiveDetector.cc` Z. 95–101 („Ignore hits outside of a
  +-1 us time window for all detectors except TPC“) → TPC bekommt ihr volles Driftfenster ±104 µs (~417 Pile-up-Myonen).
- **Absorber:** `T4GasH2TargetSensitiveDetector.hh` Z. 68: stoppt Pile-up-Teilchen *nach der TPC*, die in ein anderes Zeitfenster gehoeren.
  Hinter dem Target kommen nur die ~4 Myonen aus ±1 µs an.
- **Warum ±1 µs fuer den Rest:** Martins Schaetzung der Kalorimeter-Signallaenge 100–1000 ns → 1 µs = oberes Ende (eher zu viel Pile-up als zu wenig).
  TGEANT warnt selbst bei Hit-Fenstern < 500 ns, weil Teilchen ~200 ns durch den Aufbau brauchen (`T4SensitiveDetector.cc` Z. 74–77).
- Machbar: 16 min + 144 MB pro 1000 Events → 700 M: ~190,000 CPU-h. Martins Variante (Absorber aus) mit 104 µs: ~6 h/Batch → ~4.2 Mio CPU-h.

## Nebenstudie festes θ_μ' (10 mrad / 3 mrad): Fenster, Drehung, erster Test (19.12.)

- **Warum ein Fenster und kein exakt fester Winkel:** McMule wuerfelt Phasenraumpunkte und integriert ueber sie; im Userfile kann man
  nur Punkte wegschneiden, keinen Endzustandswinkel einstellen. Ein exakt fester Winkel ist ein Bereich der Breite null → kein Punkt
  faellt hinein, Integral = 0. „Fest“ heisst in einer MC-Rechnung: ein Fenster, das schmal gegen die relevante Skala ist. Hier ist das
  1/γ = 1.06 mrad (Breite des Abstrahlkegels) → **10 ± 0.1 mrad** verschmiert die Ringe nicht. (Wirklich exakt ginge nur durch Umschreiben
  des Phasenraum-Generators `PSX3_FKS` samt Jacobi-Determinante – nicht sinnvoll.)
- **Warum man um die Strahlachse drehen darf (statt φ-Fenster):** Strahl entlang z, unpolarisiert, auf McMule-Ebene kein Detektor →
  nichts zeichnet eine Richtung senkrecht zum Strahl aus. Ein Event mit Myon bei φ = 1.3 rad ist physikalisch dasselbe wie das um −1.3 rad
  gedrehte Event mit Myon bei φ = 0 (Myon **und** Photon zusammen gedreht). Statt nur die Myonen mit |φ| < 0.05 zu behalten (1.6 % des
  Rings), dreht man jedes Event so, dass sein Myon bei φ = 0 liegt → alle Events liegen „im Fenster“, φ ist exakt statt ±0.05.
  Gleiches Bild wie mit φ-Fenster, ohne Verlust. **Grenze:** gilt nur, solange nichts die Symmetrie bricht. Im Detektor (SM2 lenkt
  horizontal ab, ECAL2-Loch nicht zentriert) nicht mehr → fuer TGEANT die McMule-Events **vor** TGEANT drehen (dann landen alle Myonen am
  selben Ort), nie danach. Ungedreht (`th5`, `r5`) = Vulkan, gedreht (`th5x`, `th5y`) = Ringe/Doppelhoecker – aus demselben Lauf.
- Userfiles: `userfiles/userfile_thetafix_10mrad.f95`, `userfile_thetafix_3mrad.f95` (nur R, E_γ > 1 MeV, ξ_c = 10⁻⁵, 100 GeV fest).
- **Erster Test (19.12., 10 mrad, winzige Statistik, nur Kontrolle):** σ_R(E_γ > 1 MeV, 9.9–10.1 mrad) = 7.3·10⁻⁴ µb. Davon
  **~85 % mit E_γ > 10 GeV**, 74 % der Myonen mit E_μ' < 50 GeV, 74 % mit Q² < 0.5 GeV² (statt (p·θ)² ≈ 1 GeV²). Deutung (plausibel,
  nicht geprueft): bei festem Winkel gilt Q² ≈ E·E'·θ²; strahlt das Myon den groessten Teil seiner Energie ab, wird Q² viel kleiner und der
  Wirkungsquerschnitt (∝ 1/Q⁴) viel groesser → der „radiative Schwanz“ dominiert. Die Eikonal-Ringe sind nur bei weichen Photonen
  (≲ 100 MeV, hier ~8 %) zu erwarten → fuer die Ring-Plots nach Photonenergie trennen (Vorschlag an Maria, s. ToDo 13).

## Photonringe: warum „Eikonal“-Ringe, was harte Photonen machen, welches θ_μ' (19.12.)

- **Weiche Photonen (Eikonal-Ringe):** Ein weiches Photon aendert die Kinematik nicht → |M_{n+1}|² = Eikonalfaktor × |M_Born|². Der
  Eikonalfaktor haengt nur von den Richtungen der Myon-Linien ab (`pre/eikonal.f95`, EIKMM): je Linie ein geboosteter Hertz-Dipol
  (∝ sin²θ/(1−β cosθ)², Maximum bei θ ≈ 1/γ, Krater genau in Flugrichtung; Formel noch in Jackson Kap. 15 nachpruefen) plus
  Interferenz zwischen einlaufender und auslaufender Linie. Deshalb ist das Muster universell und unabhaengig von der Photonenergie –
  das sind die Ringe, die die Nebenstudie zeigen soll.
- **Harte Photonen:** Sie fliegen ebenfalls bevorzugt in Richtung der strahlenden Linie (die kollinearen Pole 1/(p·k) bleiben), aber
  (a) die Faktorisierung gilt nicht mehr → die Winkelform aendert sich (der Krater kann sich fuellen), und (b) das Gewicht der beiden
  Ringe verschiebt sich: strahlt das **einlaufende** Myon hart ab, trifft es mit weniger Energie auf; bei festem θ_μ' ist dann
  Q² ≈ E·E'·θ² kleiner und σ ∝ 1/Q⁴ viel groesser → harte Photonen sammeln sich um die **Strahlachse**, der Ring um das auslaufende
  Myon wird schwach. Passt zum Testlauf (85 % bei E_γ > 10 GeV); die genaue Winkelform zeigt erst der volle Lauf (Plausibilitaet,
  nicht geprueft). Deshalb werden die Ring-Histogramme dreifach gefuellt: alle / 1–100 MeV / > 200 MeV.
- **Welches θ_μ':** Jeder Ring hat Maxima bei ±1/γ ≈ ±1.06 mrad um seine Linie (E' ≈ E bei weichem Photon). Bei **10 mrad ≈ 9/γ**
  sind die Doppelhoecker bei ±1.06 und 10 ± 1.06 mrad klar getrennt; bei **3 mrad ≈ 2.8/γ** fliessen die inneren Hoecker (1.06 und
  1.94 mrad) ineinander – genau der gewollte Kontrast. Optional ein Zwischenpunkt **5 mrad** (Uebergang; gleiche Rechenzeit, σ ∝ 1/θ⁴
  → 16× mehr als bei 10 mrad). Noch zu pruefen: liegen die Ringe bei 10 mrad (≈ 36 cm von der Achse am ECAL2) im ECAL2?

## σ_R(ξ_c) ohne Photon-Cut: exakt linear in log ξ_c (19.12.)

- Plot `19_12_sigmaR_vs_xic.png` (`Code/plot_R_spectrum_xi_scan.py`): σ_R faellt um **0.6924 ± 0.0002 µb pro Dekade ξ_c**
  (= 18.5k Events bei 700 M), χ²/ndf = 12.0/8, von ξ_c = 10⁻¹¹ (8.18 µb) bis 10⁻² (1.95 µb). Genau um diesen Betrag waechst NLO0.
- Das Spektrum E_γ > 0 ist oberhalb von ξ_c fuer alle Laeufe gleich (`19_12_R_spectrum_xi_scan*.png`) → die gesamte Aenderung steckt
  in den Gegen-Events bei E_γ = 0. Die Steigung ist die Eikonal-Rate pro Dekade (dσ/dlog₁₀E_γ ≈ 0.69 µb im flachen Teil des Spektrums).

## Trees nach jedem Schritt: Normierung mitschreiben (19.12.)

- Ein Event aus der Eventgenerierung ist ein Eintrag mit Gewicht ±1. Um Event-Zahlen in µb umzurechnen oder Photon-, Rest- und
  Negativ-Sample im richtigen Verhaeltnis zu addieren, braucht man **σ pro Event** jedes Samples (Photon-Sample ~4 µb, Rest-Sample
  ~26,203 µb bei ε = 1 MeV). Heute steht die Normierung (max|w|, Zahl akzeptierter Events) nur in `lhe_to_root.log`, das bei jedem Lauf
  ueberschrieben wird.
- **Beruecksichtigt (Plan, Maria 19.12. einverstanden):** in jede ROOT-Datei ein kleiner Info-Tree mit σ des Pieces, Zahl der Events,
  ξ_c, ε, Photon-Modus, Seed, max|w|; dazu Sample-Flag und eindeutige Event-ID pro Event, damit die Zuordnung ueber TGEANT und PHAST
  hinweg erhalten bleibt (Details ToDo 11).

## Technisches

- `pymule create` schreibt bei NLO0 auch im nicht-interaktiven Modus ξ = 1.0 ins Menue → immer von Hand korrigieren.
- McMule hat fuer `mp2mpR` keinen technischen Soft-Cut (`softcut = -1`, Marco 02.12.) → keine eingebaute Untergrenze fuer kleine ξ_c.
- Mehrere Integrationsjobs ohne Warten abschicken: `commands/submit_mcmule_gen4vecs_env.sh` mit
  `qsub -v USERFILE=…,OUTPUTFOLDER=… commands/submit_mcmule_gen4vecs_env.sh` (aus einer Login-Shell, damit gfortran aus spack mitkommt).
- VEGAS-χ² in AMBER-Kinematik: alte Laeufe hatten 25 × 20 M + 50 × 80 M Punkte pro Piece; mehr Punkte senken χ² nicht.


## TGEANT-Rechenzeit: 96 % gehen in die TPC-Wellenformen (Zeittest 19.12., Claude)

**Aufbau:** dieselben 200 Events (`part_10_…_seed10009_batch0_1000.root`, Seed 12345) mehrmals durch TGEANT, jedes Mal ein
Schalter anders; Kopien von `settings_Mary_root.xml` und `alignment_prm.xml` im Scratch, Produktion unveraendert. Lokal auf themis
(dort 0.99 s/Event, auf dem Cluster 1.58 s/Event; gemessen sind nur die **Verhaeltnisse**). Laufzeit-Rauschen: 3 Basislaeufe 0.4 %.

| Variante | Zeit relativ | Ausgabe .tgeant.gz pro Event |
|---|---|---|
| Basis (wie Produktion) | 1.00 | 141 kB |
| `readoutEveryPad=false` (nur Pads mit Signal auslesen) | **0.066** | 10.6 kB |
| `simulateElectronicNoise=false` | 1.00 | 13.4 kB |
| `generatePadResponse=false` (gar keine Wellenformen) | 0.041 | 5.9 kB |
| ohne Pileup | 1.78 (langsamer!) | 125 kB |
| Gflash / Kalorimeter-Cuts ×4 / globaler Cut 100 m | 0.986 / 0.984 / 0.978 | ~140 kB |
| `saveASCII=false` (Schreiben) | 0.948 (inkl. Schreiben) | keine Datei |

**Was eine TPC-Wellenform ist (Quelle: TGEANT-Code):**
- Die TPC hat 2 Driftzellen × 64 Pads = 128 Pads (`T4TPCPadPlaneImplementations.hh` 871–905).
- Fuer jedes ausgelesene Pad tastet TGEANT den induzierten Strom alle 40 ns ab (`T4AnalyseTPCPads.hh:51`). Mit Pileup ist das
  Zeitfenster durch das Pileup-Gate festgelegt: 2692 Werte ≈ 107.7 µs pro Pad.
- Dann wird gemessenes Elektronikrauschen addiert (zufaelliges Event aus `Noise_File.txt`, 4999 × 2692), das Signal mit der
  Antwort der Elektronik gefaltet (FFT-Faltung mit ROOT `TF1Convolution`, `T4TPCShaping.cc` 110–160) und in ADC-Werte digitalisiert.
- Diese Faltung, 128-mal pro Event, ist der teure Teil. Mit `readoutEveryPad=true` passiert das fuer **alle** 128 Pads, auch fuer
  die ~125, auf die gar nichts trifft (dort nur Rauschen). Basis: 1.71 MB/Event unkomprimiert, davon 98.9 % Wellenformen.
- Mit `readoutEveryPad=false` bleiben ~3 Wellenformen pro Event: die zentralen Pads (Strahl/Pileup-Myonen, in allen Events) und die
  Pads des Rueckstossprotons – volle Laenge, mit Rauschen. Verloren gehen nur die reinen Rausch-Wellenformen der leeren Pads.
- Die TPC-Physik selbst (Ionisation, Drift, Signal) bleibt in allen Varianten ausser `generatePadResponse=false` erhalten.

**Benutzt CORAL die Wellenformen?** Gelesen ja, die Amplituden aber nicht: pro Wellenform ein „Cluster“ in der Padmitte zur Zeit
des ersten Samples, ohne Schwelle (`CsActiveTargetGasH2Detector.cc` 61–116). Mit `readoutEveryPad=true` bekommt CORAL also
jedes Event 128 TPC-Cluster, meist aus reinen Rausch-Pads; die TPC ist im Tracking nicht abgeschaltet (`PRM_MC.opt` 221, 247–248).
PHAST `u300` nutzt keine TPC-Daten. **Nicht gemessen:** ob diese Cluster Spuren/Vertices aendern und wie viel CORAL-Zeit sie kosten.

## Strahlrichtung am Vertex: Vielfachstreuung, kein Magnet (19.12., Claude)

- McMule erzeugt den Strahl exakt entlang +z. TGEANT rechnet den Startpunkt (z = −8000 mm) geradlinig zurueck, ohne Magnetfeld
  (`T4Extrapolate.cc:31`), und Geant4 fliegt den Strahl dann durch das Material bis zum Vertex.
- Am Vertex (1000 Pilot-Events): Neigung in x und y symmetrisch, Mittelwert −1.4 / +1.8 µrad (≈ 0), rms 44 µrad in beiden
  Richtungen; die Ablenkung waechst mit der Vertex-Position (Median 32 µrad bei z ≈ −355 cm, 42 µrad bei z ≈ −300 cm).
  Ein Magnet wuerde in **eine** Richtung ablenken (Mittelwert ≠ 0, nur in der Biegeebene). Symmetrisch und mit der
  durchflogenen Materialmenge wachsend = Vielfachstreuung.
- TGEANT setzt den McMule-Endzustand unrotiert ein (relativ zu +z). Der simulierte Streuwinkel relativ zum tatsaechlichen Strahl ist
  daher nicht der von McMule erzeugte → Frage an Jan (KW52 Punkt 2).

### Nachtrag 19.12. spaet: Rekonstruktion mit `readoutEveryPad=false` unveraendert (gemessen)
- Gleiche TGEANT-Events (1000), Kopie A mit allen 128 Wellenformen vs. Kopie nur mit den 2 zentralen Pads (1, 65), gleiche CORAL-
  Optionen (`PRM_MC.opt` + Overrides aus `coral_phast.job`, `mDST MCgen 0`) und gleicher CORAL-Seed, installiertes PHAST `u300`:
  **0 Unterschiede** in 186 Branches × 1000 Events. Ohne jede TPC-Wellenform: winzige Aenderungen (vz rms 0.0095 cm, Q²_reco relativ
  9·10⁻⁵), weil die Spuren dann die 2 TPC-Treffer verlieren.
- Im mDST: A 128 TPC-Treffer pro Event (je volle Wellenform), davon 2 an Spuren; `false` 3.1 pro Event, davon 2 an Spuren.
- Direkter Vergleich A vs. eigene `false`-Simulation ist Event fuer Event nicht moeglich (andere Zufallszahlen → anderer Pileup);
  Kontrolle mit anderem Seed zeigt dieselbe Streuung. Verteilungen: KS-p 0.19–0.95, Effizienz 0.973 in beiden.
- Zeit/Groesse pro Event: TGEANT 0.997 → 0.072 s, CORAL 0.068 → 0.013 s, `.tgeant.gz` 144 → 10.8 kB, mDST 175 → 13.4 kB.

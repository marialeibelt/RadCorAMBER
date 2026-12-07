# Mail an Jan – Fragen und Vorschläge zur Simulation (Entwurf, 07.12.2026)

**Betreff:** Strahlungskorrekturen μp – Einstellungen für das große Sample (Fragen + Vorschläge)

Hallo Jan,

bevor ich die große Simulation (Ziel ~700 Mio. Events, mit Beamspread) starte, möchte ich einige Einstellungen mit dir festlegen. Ein späteres Ändern hieße, alles neu zu rechnen (~0.2 Mio. CPU-Stunden, ~100 TB Zwischenspeicher). Zu jedem Punkt stehen kurz der Stand, meine Meinung und eine konkrete Frage an dich.

# 1. Beamspread

**Stand:** Die Strahlenergie variiert jetzt pro Event. Die Breite stammt aus der 100-GeV-Strahldatei (`output_compass_mu100`, 396,873 Strahlmyonen): Gauß-Fit an den Gipfel σ = 3.79 GeV (3.8 %), rms aller Myonen 3.98 GeV. Die echte Verteilung ist etwas flacher als eine Gaußkurve und auf ~88–112 GeV begrenzt. Der Wirkungsquerschnitt steigt durch den Beamspread um 0.44 % (26.32 statt 26.21 mb).

**Vorschlag:** Die Strahlenergie nicht mehr aus einem Gauß würfeln, sondern direkt aus der Strahldatei ziehen (Tabelle mit 1001 Quantilen). Dann stimmen Form, Breite und Grenzen exakt. Das ist umgesetzt und getestet, die Integration dazu läuft. Gegenüber dem Gauß ändert sich σ nur um ~0.04 %.

**Fragen:** Ist die Strahldatei die richtige Beschreibung des Strahls? Brauchen wir auch die Strahldivergenz (rms 0.72 mrad) und die Strahlposition (rms 5 × 9 mm), oder reicht die Energie?

# 2. TPC und Pile-up-Zeitfenster

**Stand:** Pile-up läuft mit einem Zeitfenster von ±104 µs (TPC-Driftzeit, ~417 Strahlmyonen pro Event). Ein Absorber im Target stoppt alle Teilchen mit |t| > 1 µs, sodass die Detektoren hinter dem Target nur ~4 Pile-up-Myonen sehen. Das kostet ~16 min pro 1000 Events.

**Meine Meinung:** Die Entscheidung hängt an der TPC.

- *Mit TPC:* das jetzige Setup behalten. Die TPC bekommt ihr volles Driftfenster, der Rest ein realistisches kurzes Fenster.
- *Ohne TPC:* Martins Empfehlung umsetzen (Absorber aus, alle Hits speichern, Zeitfenster ±1 µs) und die TPC-Simulation abschalten. Das ist realistischer für die schnellen Detektoren und spart Zeit.

**Frage:** Brauchen wir die TPC (Q² aus dem Rückstoßproton) in der Simulation?

# 3. FKS-Parameter ξ_c

**Stand:** Ich habe ξ_c = 1, 0.1 und 0.001 verglichen. Das Ergebnis NLO0 + R ist gleich (Abweichung 1.1 σ, relativ 8·10⁻⁸), auch alle Verteilungen sind gleich (χ²/ndf ≈ 1). Bei ξ_c = 0.001 haben Photonen über ~100 MeV kein FKS-Gegen-Event mehr: Das Photonspektrum ist dort glatt, und es entstehen kaum negative Gewichte.

**Vorschlag:** ξ_c = 0.001 für die Produktion.

**Frage:** Einverstanden?

# 4. Photonen

**Stand:** Die Integration beschreibt weiche Photonen korrekt: konstant 0.69 µb pro Dekade in E_γ (1/k-Spektrum), geprüft über fünf Dekaden. Die Eventgenerierung liefert aber zu wenige Photonen, im 100–300-MeV-Bereich ohne Gegenmaßnahmen nur ~20–30 % der erwarteten. Der Grund ist, dass das R-Piece nur ~2·10⁻⁵ aller Punkte bekommt.

| Methode | Photonen 0.1–1 GeV im fertigen Sample |
|---|---|
| bisher (ξ_c = 1) | ~29 % |
| ξ_c = 0.001 | ~66 % |
| R 50-fach übersampelt | ~100 % |

**Vorschläge:**

- **Hauptsample:** ξ_c = 0.001, eventuell zusätzlich R übersampeln. Das Übersampeln braucht eine kleine Änderung am McMule-Generator, die ich mit Marco abstimmen würde. Die Zählraten bleiben dabei physikalisch korrekt.
- **Kein Photon-Energieschnitt im Hauptsample.** Er würde das weiche Photon doppelt zählen.
- **Zusätzlich ein eigenes, kleines Photon-Sample** (nur reelle Abstrahlung mit E_γ > ~100 MeV, getrennt normiert) für Studien zur ECAL2-Antwort. Dieses Sample wird nicht zum Hauptsample addiert.
- In allen Samples fehlen auch ~20–40 % der harten Photonen. **Ursache gefunden:** Beim Unweighting zählt in McMule jede Iteration mit der Zahl ihrer überlebenden Events statt mit ihrem Wirkungsquerschnitt. Dadurch werden seltene Events mit großem Gewicht (Photonen) unterdrückt. Die Q²-Verteilung ist davon nicht betroffen (< 0.5 %). Ich kläre mit Marco, wie man das behebt.

**Fragen:** Reicht für die Arbeit die natürliche Photonrate im Hauptsample, oder brauchen wir das zusätzliche Photon-Sample? Ist eine Änderung am Generator (Übersampeln) für die Arbeit in Ordnung?

# 5. Cell Resampling mit Beamspread

**Stand:** Das Abstandsmaß für das Cell Resampling kennt nur die Energie und den Winkel des Myons. Mit Beamspread sieht ein Event mit etwas tieferer Strahlenergie dann genauso aus wie ein Event mit Photon. Die Folge sind ~19× mehr negative Events (2.6·10⁻⁵ statt 1.4·10⁻⁶) und viel mehr Zellen, die zu groß werden (402 statt 70).

**Vorschlag:** Im Abstandsmaß den Energieverlust (E_beam − E_μ) statt E_μ verwenden und einen Photon-Term mit Skala ~10 MeV ergänzen. Das ist nur eine Änderung im Userfile. Vor der Produktion würde ich es kurz testen.

**Frage:** Ist das so in Ordnung?

# 6. Negative Events beim Konvertieren

**Stand:** Nach dem Unweighting bleiben wenige Events mit Gewicht −1 übrig. Der Konverter verwirft sie bisher. Sie liegen alle bei großem Q² und machen dort bis zu 0.5–1 % der Events pro Bin aus. Bei 700 M Events wäre das eine Verzerrung von ~5 σ. Zusätzlich gehen durch ein zweites Unweighting 0.07–0.55 % der Events unnötig verloren.

**Vorschlag:** Alle positiven Events behalten. Die negativen Events als eigenes kleines Sample durch TGEANT schicken und in der Analyse abziehen. TGEANT kennt keine Gewichte, deshalb die Trennung in zwei Dateien. Bei 700 M wären das nur ~18,000 Events.

**Frage:** Einverstanden?

# 7. Ergebnisse zum Anschauen

- Beamspread: `McMule_Results/Figures/07_12_beamspread_overview/`, Strahldatei: `…/07_12_beamfile/`
- Photon-Cut-Scan (1/k-Spektrum): `…/07_12_photon_cut_scan/`
- Konsistenz-Check weiche Photonen (gleiche 0.69 µb pro Dekade in drei Größen): `…/07_12_soft_photon_crosscheck/`
- ξ_c-Vergleich: `…/07_12_xic_comparison/`, `…/07_12_xic_photon_noise/`

(alle unter `/nfs/momos/user/mleibelt/McMule_Results/Figures/`)

Wenn du magst, können wir die Punkte auch im nächsten Meeting durchgehen.

Viele Grüße
Maria

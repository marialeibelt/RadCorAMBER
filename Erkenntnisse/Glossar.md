# Glossar – Begriffe zum Nachschlagen

Kurze Erklärungen; ausführlich jeweils in der angegebenen Erkenntnisse-Datei. Wird laufend ergänzt.

## Energien und Variablen

- **E_γ^lab (E_γ(lab))** – Photonenergie im **Laborsystem** (Target ruht, Myonstrahl 100 GeV). Das ist die Energie, die ECAL2 messen würde. Keine Grenze, einfach die Energie des Photons.
- **ξ (xi)** – FKS-Variable für die Photonenergie im **Schwerpunktsystem**: ξ = 2E*_γ/√s (dimensionslos, √s = 13.73 GeV, maximal ≈ 0.994). Umrechnung für Photonen in Vorwärtsrichtung (fast alle): **E_γ^lab ≈ ξ · 100 GeV**. Für Photonen unter größerem Winkel ist E_γ^lab bei gleichem ξ kleiner. → KW49 „Begriffe: ξ, ξ_c …“
- **ξ_c** – FKS-**Grenze**. Photonen mit ξ < ξ_c bekommen in R ein Gegen-Event, darüber nicht. In Laborenergie für Vorwärtsphotonen: ξ_c = 1 ≈ 100 GeV, 0.1 ≈ 10 GeV, 0.01 ≈ 1 GeV, 0.001 ≈ 100 MeV. Das physikalische Ergebnis NLO0 + R hängt **nicht** von ξ_c ab, nur die Aufteilung zwischen den Pieces. → KW49 „ξ_c = 1 oder 0.1 – einfach erklärt“, KW50 „ξ_c = 0.001 …“
- **xinormcut** – unser Eingabeparameter für ξ_c („xi“ in `inputstrings`, `X1.00000` im Dateinamen). ξ_c = xinormcut · ξ_max. ⚠️ pymule setzt ihn für NLO0 nicht → Menü von Hand anpassen (Recipe).
- **xicut / xieik** – derselbe ξ_c-Wert im R-Piece (`xicut`) bzw. im NLO0-Piece (`xieik`, „eikonal“). Müssen gleich sein.
- **softcut** – technischer Abschneider im R-Piece (ξ < softcut wird übersprungen); für `mp2mpR` −1 = aus. Kein ξ_c.
- **Photon-Cut ε** – Schnitt E_γ^lab > ε im Userfile. Nur in reinen R-Läufen sinnvoll (Referenz für das Photonspektrum). In der Produktion nicht verwenden: Ein Cut nur in R zählt das weiche Photon doppelt (+0.69 µb pro Dekade zwischen ε und ξ_c · 100 GeV). → KW50 „Photon-Cut nur in R“
- **Q²** – Impulsübertrag, aus dem Myon (Q2mu) oder aus dem Proton (Q2p).

## McMule-Pieces und Events

- **NLO0** – Events ohne Photon: Born + virtuelle Korrektur + Vakuumpolarisation (Piece A) + das analytisch integrierte weiche Photon bis ξ_c.
- **R** – Events mit einem reellen Photon, FKS-subtrahiert.
- **Gegen-Event (counter-event)** – zu jedem R-Event mit ξ < ξ_c ein Event ohne Photon (ξ = 0) mit negativem Gewicht. Hebt die weiche Divergenz auf.
- **1/k-Spektrum** – weiche Photonen: gleich viel Wirkungsquerschnitt pro Dekade in E_γ (bei uns 0.69 µb pro Dekade). → KW50 „Warum erwartet man ein 1/k-Spektrum“
- **N / C / CU** – Modi der Eventgenerierung: N = gewichtet; C = Cell Resampling (negative Gewichte mit Nachbarn verrechnen); CU = C + Unweighting (alle Gewichte ±1). Für TGEANT braucht man CU.
- **Negative Events** – nach CU übrig gebliebene Events mit Gewicht −1. Sollten als eigenes Sample durch TGEANT und dann abgezogen werden. → KW50 „Negative Events …“

## Eventgenerierung

- **VEGAS-Gitter** – verzerrt die Zufallszahlen so, dass dort viele Punkte landen, wo der Integrand groß ist.
- **Jacobi-Faktor** – wie viel Phasenraum ein Punkt vertritt (klein, wo viele Punkte liegen; groß, wo wenige). Gewicht = f(x) × Jacobi. → KW50 „Begriffe einfach erklärt“
- **prob, xjac** – McMule teilt die Punkte einer Iteration nach prob_i = |σ_i| / Σ|σ| auf die Pieces auf (R: ~2·10⁻⁵ bei ξ_c = 1). Jedes Event bekommt dazu den Faktor xjac = 1/prob.
- **Übersampeln** – R absichtlich mehr Punkte geben (z. B. × 50). Jedes R-Event wird dafür entsprechend leichter. Gewichtete Verteilungen bleiben physikalisch, nach dem Unweighting ist die Photonrate wieder die natürliche. → KW49 „Übersampeln – ganz einfach erklärt“
- **Gewichtet vs. gezählt** – Histogramm mit Gewichten = physikalisch (σ pro Bin). Bloßes Zählen = nur die Sampling-Dichte.
- **EVENT_DISTANCE** – Abstandsmaß fürs Cell Resampling, steht im **Userfile** (jetzt nur E_μ, θ_μ). Mit Beamspread sollte der Energieverlust E_beam − E_μ hinein, weil ein tieferer Strahl sonst wie ein Photon aussieht. → KW50 „Begriffe einfach erklärt“
- **nenter, itmx** – Punkte pro Iteration (× 1000) und Zahl der Iterationen. In der Eventgenerierung für alle Pieces zusammen. nenter muss ≥ ~2400 sein, sonst Absturz (R bekommt < 50 Punkte). → KW49 „Absturz bei nenter = 2000“

## Strahl und TGEANT

- **Beamspread** – Breite der Strahlenergie, σ/E₀ = 3.8 % (Gauß-Fit an die 100-GeV-Strahldatei).
- **rms** – root mean square, hier die Standardabweichung √⟨(x − ⟨x⟩)²⟩: Breite aus allen Einträgen. Bei einer Gaußkurve gleich dem Fit-σ, sonst nicht (der Fit wird vom Gipfel bestimmt). Strahldatei: σ_Fit = 3.79 GeV, rms = 3.98 GeV.
- **Strahldatei** – simulierte Teilchen des 100-GeV-Strahls der M2-Beamline (Position, Richtung, Impuls; Flag 2 = Strahlmyon, 3 = Halo). ROOT-Version `nretza/old/Input/output_compass_mu100new.root` (Beamspread-Breite), Binär-Version `output_compass_mu100.dat` für die TGEANT-Pile-up-Myonen.
- **Kurtosis** – Form einer Verteilung über die Breite hinaus. 0 = Gauß, negativ = flacher und kürzere Ausläufer. Die Strahlenergie hat −0.41. → KW50 „Kurtosis“
- **Halo** – Myonen neben dem eigentlichen Strahl (aus Zerfällen außerhalb der Strahloptik), breit verteilt, niedrigerer Impuls.
- **Pile-up** – weitere Strahlmyonen, die während des Events durch den Detektor fliegen (2 MHz, alle ~500 ns eins).
- **timeGate** – Zeitfenster für Pile-up (jetzt ±104 µs = TPC-Driftzeit → ~417 Myonen pro Event).
- **Pile-up-Absorber** – stoppt im Target alle Teilchen mit |t| > 1 µs → hinter dem Target nur ~4 Pile-up-Myonen. → KW50 „Pile-up-Einstellungen“

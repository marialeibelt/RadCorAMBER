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

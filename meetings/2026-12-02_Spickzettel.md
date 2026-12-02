# Spickzettel Meeting Mi 02.12.2026, 16:00

Details: `meetings/2026-KW49_ToDo.md` · `Erkenntnisse/2026-KW49_Erkenntnisse.md`
Plots: `/nfs/momos/user/mleibelt/McMule_Results/Figures/` und `/nfs/momos/user/mleibelt/AMBER_Results/Figures/`

## 1. Photonspektrum – Hauptergebnis
- **Integration ist korrekt:** R-Piece flach in log E_gamma (~1/k), 0.69 ub pro Dekade von 1 MeV bis ~300 MeV,
  Maximum um ~10 GeV, Abfall am kinematischen Limit (~100 GeV). Alter Lauf mit linearen Bins stimmt oberhalb 300 MeV
  ueberein, war darunter blind.
  -> `01_12_Ronly_photon/01_12_Ronly_photon_logEph.png`
- **Verlust in der Eventgenerierung:** unter 10 MeV **keine** Photonen in N, C oder CU (schon in N!);
  0.1–1 GeV: N ~140 %, C ~90 %, **CU ~30 %** der erwarteten Photonen.
  -> `01_12_photon_N_C_CU/01_12_photon_N_C_CU_ratio_per_decade.png`, `…/01_12_photon_counts_per_bin.png`
- Vermutung: Generator sampelt nach dem VEGAS-Gitter; im weichen Bereich ist R nach der FKS-Subtraktion klein ->
  weiche Photonen nur als seltene Events mit grossem Gewicht. C und U verlieren zusaetzlich.
- 18.3-M-CU-Sample: nur 1,083 Photonen, 77 davon bei 100–300 MeV.
- N bei 0.1–1 GeV "140 %": nur ~40 gewichtete Photon-Events mit grossen Gewichten -> Fehler ~+-70 %, mit 100 % vertraeglich.
- **Hoecker im Spektrum bei ~3–30 GeV** (log10(E/MeV) ~ 3.5–4.5, auch in der Integration): 80 % dieser Photonen fliegen
  naeher an der Strahlrichtung (ISR-artig); bei diesen Events ist Q2 aus dem Myon im Median 2x so gross wie das echte Q2 aus
  dem Proton. Deutung: harte ISR senkt die effektive Strahlenergie -> echtes Q2 kleiner -> Wirkungsquerschnitt (~1/Q4) groesser
  -> harte ISR-Photonen werden verstaerkt (Strahlungsschwanz). Bei 30–100 GeV 94 % ISR-artig, Q2mu/Q2p ~ 19.

## 2. Weitere Ergebnisse
- **xi_c-Test:** NLO0 + R bei xi_c = 0.1 und 1.0 gleich (0.9 sigma, rel. 7e-8).
- **F-Vergleich devel vs. event-generator:** gleich (3e-8); alte 1e-6-Abweichung statistisch. Devel rechnet mit alpha = 1.
- **Fluktuationen um 1.4 mrad:** VEGAS-Gitter (50 Intervalle) sampelt ab ~1.3 mrad duenn.
- **AMBER-Kinematik** (0.316–2 mrad): sigma_NLO = 0.25414 mb, A-Fix +1.17 %, **aber VEGAS-chi2 ~40,000–64,000** (voll: ~1).
- **Beamspread:** sigma/E0 = **3.8 %** aus der 100-GeV-Strahldatei (`output_compass_mu100`); Integration
  sigma_NLO = 26.32142 mb (+0.44 % ggue. ohne); 2.8 M Events: E_beam = 99.7 +- 3.8 GeV, Kinematik nach Boost pro Event exakt.
  -> Plots: `McMule_Results/Figures/02_12_evtgen_beamspread_2.8M/`
- **Pile-up = Ueberlagerung mit weiteren Strahlmyonen:** Bei 2 MHz Strahlrate fliegen waehrend eines Events weitere
  Myonen durch den Detektor (in +-1 us ~4, in +-104 us ~400). TGEANT simuliert das Streu-Event aus McMule und ueberlagert
  zusaetzliche Strahlmyonen aus der Strahldatei (Position, Winkel, Impuls des echten Strahls). Wichtig fuer realistische
  Detektor-Hits, Untergrund und Rekonstruktion; die Pile-up-Myonen haben keine Streuung.
- **Pile-up-Simulation:** Strahldatei von Martin; Test 10 Batches: **16 min CPU, 144 MB pro Batch** (ohne: 27 min, 127 MB).
  **18.3 M Events komplett durch TGEANT** (2.4 TB, alle Jobs fehlerfrei). TGEANT-Analyse auf 2.4 M Events:
  -> `AMBER_Results/Figures/02_12_NLO_CU_24_11_pileup_part1-2_truth/` (Zoom E_mu um 100 GeV: `h_muon_energy_zoom.png`:
  elastische Kante 99.91–100 GeV = Rueckstoss Q2/2M_p bis 85 MeV, darunter der Strahlungsschwanz)
- Kleinkram: McMule-Generator stuerzt bei nenter = 2000 ab (SIGFPE) -> nenter >= 5000. 20 von 2.4 M Events in TGEANT
  durch Geant4-Geometrie-Warnung (`mirror_sphere`) verloren (0.0008 %).

## 3. Fragen an Marco
1. Wie erzeugt man **weiche Photonen / 200-MeV-Photonen** effizient in der Eventgenerierung?
   Idee: eigener R-Lauf mit Photon-Cut fuer Photon-Events + NLO0 + R(unter Cut) fuer den Rest (Slicing auf Event-Ebene).
2. Gibt es wirklich **keinen Soft-Photon-Cut**? (`softcut` fuer `mp2mpR` = −1, aus)
3. Gibt es einen **bevorzugten Phasenraum** im Programm?
4. Photon in **`EVENT_DISTANCE`** (Cell Resampling) aufnehmen?
5. **VEGAS-chi2 in AMBER-Kinematik** so gross – warum, was tun?
6. **Absturz bei nenter = 2000** – bekannt?
7. Wofuer steht **Piece A** genau?

## 4. Fragen an Jan
1. **timeGate** fuers Kalorimeter? Jetzt +-104.28 us (~400 Pile-up-Myonen/Event), Martin schlaegt 100–1000 ns vor.
2. **TPC ja/nein?** (Proton-Seite / Q2 aus dem Proton; TPC-Signale sind laut Martin teuer)
3. Martins Empfehlung uebernehmen: `saveHitsOutsideTimeWindow = true`, `usePileUpAbsorber = false`, alles ueber timeGate?
   (Achtung: dann muss timeGate klein sein, sonst ~6 h pro Batch)
4. Nebenkapitel **Beamspread** in der Arbeit ok?

## 5. Naechste Schritte (Vorschlag)
- Nach Marcos Antwort: Strategie fuer Photonen (Slicing / anderes xi_c / EVENT_DISTANCE) testen.
- Nach Jans Antwort: finale Pile-up-Settings, dann Produktion mit Beamspread (Ziel 700 M) in Chunks.
- Coral/Phast fuer das 18.3-M-Pile-up-Sample (2.4 TB TGEANT-Dateien liegen bereit).

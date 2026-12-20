# Quellen für die Introduction – noch selbst prüfen

Die Keys stehen so in `chapters/Introduction.tex` und erscheinen im PDF als **??**, bis ein Eintrag in
`bibliography.bib` existiert. BibTeX am besten direkt von INSPIRE holen (Paper suchen → "cite" → BibTeX)
und dabei den Key auf den Namen unten setzen (oder den Key in der .tex anpassen).

Spalte "Was prüfen" = die Aussage bzw. Zahl, die in der Introduction aus dieser Quelle stammt.

| Key | Paper | Link | Was prüfen |
|---|---|---|---|
| `Lamb1947` | Lamb & Retherford, Phys. Rev. 72, 241 (1947) | https://doi.org/10.1103/PhysRev.72.241 | 2S1/2 liegt über 2P1/2 (Lamb Shift) |
| `CODATA2010` | Mohr, Taylor, Newell, Rev. Mod. Phys. 84, 1527 (2012) | https://doi.org/10.1103/RevModPhys.84.1527 | r_p = 0.8775(51) fm |
| `Bernauer2010` | Bernauer et al. (A1), PRL 105, 242001 (2010) | https://doi.org/10.1103/PhysRevLett.105.242001 · [arXiv:1007.5076](https://arxiv.org/abs/1007.5076) | r_p = 0.879(8) fm (Fehler in Quadratur aus stat/syst/model/group) |
| `Pohl2010` | Pohl et al. (CREMA), Nature 466, 213 (2010) | https://doi.org/10.1038/nature09250 | r_p = 0.84184(67) fm |
| `Antognini2013` | Antognini et al. (CREMA), Science 339, 417 (2013) | https://doi.org/10.1126/science.1230016 | r_p = 0.84087(39) fm; ~7σ zu CODATA-2010 |
| `Beyer2017` | Beyer et al., Science 358, 79 (2017) | https://doi.org/10.1126/science.aah6677 | kleiner Radius aus H-Spektroskopie (0.8335(95) fm) |
| `Fleurbaey2018` | Fleurbaey et al., PRL 120, 183001 (2018) | https://doi.org/10.1103/PhysRevLett.120.183001 · [arXiv:1801.08816](https://arxiv.org/abs/1801.08816) | großer Radius aus H-Spektroskopie (0.877(13) fm) |
| `Bezginov2019` | Bezginov et al., Science 365, 1007 (2019) | https://doi.org/10.1126/science.aau7807 | kleiner Radius aus H-Lamb-Shift (0.833(10) fm) |
| `Xiong2019` | Xiong et al. (PRad), Nature 575, 147 (2019) | https://doi.org/10.1038/s41586-019-1721-2 | Kalorimeter statt Spektrometer; Q² bis 2·10⁻⁴ GeV²; r_p = 0.831 ± 0.007 (stat) ± 0.012 (syst) fm |
| `Lin2021` | Lin, Hammer, Meißner, Phys. Lett. B 816, 136254 (2021) | https://doi.org/10.1016/j.physletb.2021.136254 · [arXiv:2102.11642](https://arxiv.org/abs/2102.11642) | dispersionstheoretische Analyse der e-Streudaten → kleiner Radius |
| `CODATA2018` | Tiesinga et al., Rev. Mod. Phys. 93, 025010 (2021) | https://doi.org/10.1103/RevModPhys.93.025010 | r_p = 0.8414(19) fm |
| `PRadII` | Gasparian et al., PRad-II Proposal (2020) | https://arxiv.org/abs/2009.10510 | höhere Präzision, kleinere Q² |
| `ULQ2` | **Quelle noch suchen** (ULQ2-Experiment, ELPH/Tohoku) | – | Elektronenstreuung bei sehr kleinem Q² |
| `MUSE` | Gilman et al., MUSE Technical Design Report (2017) | https://arxiv.org/abs/1709.09753 | PSI, e± und μ± bei niedrigen Impulsen |
| `AMBERProposal` | COMPASS++/AMBER Proposal Phase-1, CERN-SPSC-2019-022 / SPSC-P-360 | https://cds.cern.ch/record/2676885 | 100 GeV Myonstrahl; projizierter Fehler (AMBER-Punkt in der Abbildung) |
| `KarlPAW25` | **Quelle der Abbildung PCR.pdf** (Karl, PAW25) – Link selbst eintragen | – | Abbildung; Key wurde von `Karl PAW25` umbenannt (kein Leerzeichen im Key) |

## Aussagen ohne eigene Quelle (selbst nachrechnen / entscheiden)
- **~5σ zwischen μH und MAMI:** (0.879 − 0.84087) / 0.0078 ≈ 4.9σ, selbst aus den Werten oben nachgerechnet.
- **~7σ zu CODATA-2010:** (0.8775 − 0.84087) / 0.0051 ≈ 7.2σ; steht so auch in Antognini 2013.
- **Lamb Shift in H fast vollständig QED (Selbstenergie + Vakuumpolarisation), Protongröße nur kleiner Rest:** Standardaussage; Beleg z. B. aus einem Lehrbuch zur Atomphysik/QED oder aus CODATA (Theorie der H-Energieniveaus).
- **Finite-Size-Anteil am Lamb Shift: ~0.01 % in H, ~2 % in μH:** H: grob abgeschätzt mit ΔE_fs(2S) = (2/3n³)(Zα)⁴ m_r³ r_p² ≈ 0.14 MHz von ~1058 MHz. μH: aus ΔE_L = 206.03 − 5.23 r_p² meV (Antognini 2013) → ~3.7 meV von ~202 meV. Beides mit einer Quelle belegen.
- **„Gleicher Radius“ in Spektroskopie und Streuung** (Steigung von G_E bei Q²=0): Standardaussage, z. B. in CODATA oder einem Review zum Proton Radius Puzzle belegen.
- **Bohr-Radius a = ħ/(m_r c α)**: Lehrbuch.
- **Finite-Size-Verschiebung ΔE_fs = (2π/3) αħc |ψ_nS(0)|² r_p², |ψ_nS(0)|² = 1/(π a³ n³)** (Gl. `eq:finite_size`): Lehrbuch Atomphysik/QM, oder z. B. Antognini 2013 bzw. Reviews zum Proton Radius Puzzle (dort meist in natürlichen Einheiten: (2/3n³)(Zα)⁴ m_r³ r_p²).
- **Bohr-Radius 186× kleiner:** Verhältnis der reduzierten Massen m_r(μp) / m_r(ep) ≈ 185.8.
- **Finite-Size-Effekt ∝ m_r³:** |ψ_nS(0)|² ∝ 1/a³ ∝ m_r³ → 186³ ≈ 6·10⁶.
- **Strahlungskorrekturen ∝ ln(Q²/m_ℓ²):** Standardaussage, z. B. aus Vanderhaeghen et al. 2000 (in der Arbeit schon als `Vanderhaeghen2000` zitiert) oder dem McMule-Paper belegen.
- **Den CDS-Link zum AMBER-Proposal** bitte selbst kontrollieren; die Record-Nummer weiß ich nicht sicher.

# Quellen für das Theoretical-Background-Kapitel – noch selbst prüfen (eingefügt 20.12.)

Keys stehen so in `chapters/Theoretical Background.tex`. Bei Lehrbüchern ggf. Kapitel/Seite ergänzen
(`\cite[Ch.~X]{Key}`). Gleichungsnummern bei Vanderhaeghen2000 sind schon in der .tex (`\cite[Eq.~(A10)]{…}`).

| Key | Quelle | Link | Wofür (Stelle im Kapitel) |
|---|---|---|---|
| `Thomson2013` | M. Thomson, *Modern Particle Physics*, Cambridge University Press (2013) | – | Fermis Goldene Regel; Übergangsrate mit 1/(2E₁·2E₂) und Division durch den Fluss (Kap. 3) |
| `PDG` | Particle Data Group, Review „Kinematics“ (neueste Ausgabe; 2024: Navas et al., Phys. Rev. D 110, 030001) | https://pdg.lbl.gov | dΓ, Phasenraum, 2→n-Wirkungsquerschnitt, Mandelstam, dσ/dt, Källén-Funktion |
| `PeskinSchroeder1995` | M. Peskin, D. Schroeder, *An Introduction to Quantum Field Theory*, Addison-Wesley (1995) | – | E₁E₂|v₁−v₂| = √((p₁·p₂)² − m₁²m₂²) (Kap. 4.5); QED-Lagrangian, Feynman-Regel −ieγ^μ, Photonpropagator, Vollständigkeitsrelation, Spuridentitäten |
| `Perdrisat2007` | Perdrisat, Punjabi, Vanderhaeghen, Prog. Part. Nucl. Phys. 59, 694 (2007) | https://arxiv.org/abs/hep-ph/0612014 | Protonvertex mit F₁, F₂ (Gl. proton_vertex); **prüfen:** G_E im Breit-System als Fourier-Transformierte der Ladungsdichte (Gl. GE_expansion) |
| `Jackson1999` | J. D. Jackson, *Classical Electrodynamics*, 3rd ed., Wiley (1999) | – | Abstrahlung einer plötzlich abgelenkten Ladung, Winkelverteilung β² sin²θ/(1 − β cos θ)² (Gl. boosted_dipole) – **Kapitel/Gleichung in Kap. 15 prüfen** (Abschnitt „Radiation emitted during collisions“ bzw. „sudden creation“) |
| `CODATA2022` | CODATA 2022 (wie in der Introduction) | – | μ_p = 2.792847; ħc (für (ħc)² = 0.0389 GeV² fm²); r_p = 0.84075(64) fm |
| `Fuchs2004` | Fuchs, Gegelia, Scherer, J. Phys. G 30, 1407 (2004) | https://arxiv.org/abs/nucl-th/0305070 | **prüfen, ob die vier ChPT-Abbildungen (EOMS vs. IR, O(q⁴)) wirklich von dort sind** (vorher `XXX`) |
| `Sachs1962` | R. G. Sachs, Phys. Rev. 126, 2256 (1962) | https://doi.org/10.1103/PhysRev.126.2256 | Sachs-Formfaktoren G_E, G_M |
| `Rosenbluth1950` | M. N. Rosenbluth, Phys. Rev. 79, 615 (1950) | https://doi.org/10.1103/PhysRev.79.615 | Rosenbluth-Formel |
| `Mott1929` | N. F. Mott, Proc. R. Soc. Lond. A 124, 425 (1929) | https://doi.org/10.1098/rspa.1929.0127 | Mott-Wirkungsquerschnitt |
| `HalzenMartin1984` | F. Halzen, A. D. Martin, *Quarks and Leptons*, Wiley (1984) | – | Mott-Formel mit Rückstoßfaktor E′/E (Lehrbuchform) |
| `Hand1963` | Hand, Miller, Wilson, Rev. Mod. Phys. 35, 335 (1963) | https://doi.org/10.1103/RevModPhys.35.335 | Dipolfit Λ² = 0.71 GeV² – **prüfen, ob das die passende Originalquelle ist** |
| `McMule2020` | Banerjee, Engel, Signer, Ulrich, „QED at NNLO with McMule“, SciPost Phys. 9, 027 (2020) | https://arxiv.org/abs/2007.01654 | **seit 20.12. nicht mehr im Theoriekapitel** (Theorie bleibt allgemein); gehört ins McMule-Kapitel: Dipol (Code `nucl/nucl_protonff.f95` Z. 30–39), nur Abstrahlung vom Myon (`nucl/nucl_mat_el.f95` `MP2MPG`, `nucl/nucl.f95` Z. 16). Prüfen, ob es ein eigenes McMule-Paper zu μp gibt. |
| `Vanderhaeghen2000` | Vanderhaeghen, Friedrich, Lhuillier, Marchand, Van Hoorebeke, Van de Wiele, Phys. Rev. C 62, 025501 (2000) | https://arxiv.org/abs/hep-ph/0001100 | Strahlungskorrekturen, App. A: Vertex (A9–A17), Selbstenergie (A22–A30), VP (A33–A40, A69, A70), weiche Abstrahlung (A43, A63, A64), IR-Aufhebung (A67, A68, A71), Protonseite/TPE (App. A 7), Radiative Tail (Sec. IV); Bethe–Heitler. Gleichungsnummern stehen in der .tex |
| `BlochNordsieck1937` | F. Bloch, A. Nordsieck, Phys. Rev. 52, 54 (1937) | https://doi.org/10.1103/PhysRev.52.54 | Aufhebung der IR-Divergenzen (virtuell + reell weich) |
| `Jegerlehner2019` | F. Jegerlehner, Beitrag zu alphaQED, arXiv:1905.05078 (Titel/Journal selbst prüfen; auf diese Arbeit verweist die Doku von alphaQEDc19, das McMule für die hadronische VP nutzt) | https://arxiv.org/abs/1905.05078 | hadronische Vakuumpolarisation aus e⁺e⁻ → Hadronen über Dispersionsrelation |
| `M.Depour` | Mehrans Arbeit (Abbildung Processes_Mehran.pdf) | – | wird durch die neue Prozess-Abbildung ersetzt |

## Ohne Quelle, weil selbst hergeleitet (numerisch geprüft 20.12., Claude)
- Theorie-Zahlen (Claude 20.12., nachgerechnet): B(Q²) = (v²+1)/(2v)·L_v − 1 für e/μ bei Q² = 10⁻³: 7.25/0.0295, bei 4·10⁻²: 10.94/0.806 (Gl. B_coefficient);
  magnetischer Anteil τμ_p² = 0.22 % bzw. 8.9 %; 1/γ_μ = m_μ/E_μ = 1.06 mrad bei 100 GeV; δ_G < 10⁻⁹ (Spurrechnung, ∝ 1/E²).
- Dipol-Radius r_p = √12/Λ ≈ 0.81 fm (Rechnung im Text, ħc aus CODATA). δ_vac(Elektron) ≈ 1 % bei Q² = 10⁻³ GeV² aus Gl. A70 bzw. A40 (beide 1.02 %).
- E′_μ exakt (Gl. outgoing_muon_energy), dQ²/dθ, dQ²/dΩ, dσ/dΩ exakt, Hadrontensor in Sachs-Form, |M_Born|² exakt:
  mit direkter Spurrechnung (Dirac-Matrizen numerisch) bei E = 100 GeV, θ = 0.3 und 20 mrad bis auf Rundung gleich.
  Exakte Formel vs. Rosenbluth: Abweichung 2·10⁻⁶ (0.3 mrad) bzw. 3·10⁻⁷ (20 mrad).
  Optional trotzdem „see e.g.“ auf ein Lehrbuch.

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

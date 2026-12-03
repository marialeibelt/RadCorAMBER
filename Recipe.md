# Recipe

## short workflow
* Generate 4-Vectors with McMule: (19 h)
  
* Check if seed is good (chi^2)

* Analyze 4vecs: (10 s)
  * Change input: vim /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/inputs/input_analyze_mcmule4vecs.conf
  * time /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/commands/command_analyze_mcmule4vecs.sh 
---
* Generate Events with McMule: (1h 15min ~14 M events)
  * copy all .mcmule from /out folder to /input folder
  * Change input: vim /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/inputs/input_evtgen_mcmule.conf

  * Seeds: automatisch ueber inputs/used_seeds_evtgen.txt ("auto" = naechster freier Seed; benutzte Seeds werden abgelehnt)
  * Output landet in: $basefolder/$anafolder/evtgen_<MODE>_<N>x<nenter>_seed<seed>/part_*

  * cd /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/commands/mcmule_eventgen
  * bash submit_nlo_jobs.sh CU 5000 20 auto 10   (nur CU; N wird fuer CU NICHT gebraucht)
    * alter Ablauf N + CU: bash submit_nlo_jobs.sh NCU 5000 20 auto 10 (Dieser Fall dauert: 45 min + 30 min; 50 GB)
    * nur N (gewichtet, ~55 GB pro Job): bash submit_nlo_jobs.sh N 5000 20 auto 1
    * nur C (Cell Resampling ohne Unweighting, gewichtet, ~55 GB pro Job): bash submit_nlo_jobs.sh C 5000 20 auto 1
  !!! nenter >= 5000 verwenden: mit nenter = 2000 stuerzt McMule sofort ab (SIGFPE), siehe Erkenntnisse KW49
    Grund: R bekommt nur ncall·σ_R/σ_ges Calls; unter 50 Calls/Iteration wird ng = 0 in PREPARE_VEGAS -> Division durch 0.
    Bedingung: 1000·nenter·σ_R/σ_ges >= 50 (24_11-Integration: nenter >= 2337). Details Erkenntnisse KW49 (03.12.).

!!! pymule-Falle bei xi != 1 (03.12.2026): `pymule create -xi X` setzt X nur fuer Pieces mit R, F oder C im Namen.
    `mp2mpNLO0` bekommt im menu-mp2mp.menu immer 1.0, obwohl NLO0 im event-generator-Build xieik = xinormcut·… benutzt.
    -> Nach command_create.sh die NLO0-Zeile im Menue von Hand auf dasselbe xi setzen (NLO0 und R muessen gleich sein!).

  * output anschauen:
    * head -n 200 yyy.lhe 
    * tail -n 200 yyy.lhe 
  
* Parse .lhe to .root: (< 5 min)
  * Change input: vim /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/inputs/input_mcmule_lhe_to_root.conf
    * mode="CU" fuer CU-Events; mode="N" bzw. "C" fuer gewichtete Events (Konverter laeuft dann mit --weighted:
      alle Events behalten ihr McMule-Gewicht, auch negative, kein zweites Unweighting)
    * Boost ins Laborsystem wird pro Event berechnet (funktioniert auch mit Beamspread)
  * time bash /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/commands/mcmule_eventgen/command_mcmule_lhe_to_root.sh
  
* Analyze: (2 min)
  * Change input: vim /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/inputs/input_analyze_root_NLO_batch.conf
  * time bash /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/commands/mcmule_eventgen/command_analyze_mcmule_evtgen.sh

* Split in batches: (3.5 min)
  * Change input: vim /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/inputs/input_split_root.conf
  * time bash /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/commands/command_split_root.sh

* Find first Photon Energy bin:
  * Change input: vim /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/inputs/input_find_first_mcmule_photon_bin.conf
  * time bash /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/commands/command_find_first_mcmule_photon_bin.sh
---
* Evtgen with AMBER: ( 6h pro 700,000 events; 30min pro batch)
  * Change: vim /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/inputs/input_tgeant_amber.conf
  * bash /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/commands/submit_tgeant.sh
  * check run: qstat

* Warm-up Cache: time /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/commands/command_warmup_cache.sh 

* Analyze TGEANT output: (7.5 h)
    * Change input: vim /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/inputs/input_analyze_tgeant_amber_batches.conf
    * time bash /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/commands/command_analyze_tgeant_amber_batches.sh

..................... To Do .....................

* Compare McMule & AMBER TGEANT:
  * Change input: vim /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/inputs/input_compare_mcmule_amber.conf 
  * time /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/commands/command_compare_mcmule_amber.sh 

.................................................

* Coral+Phast: (7000 batches in 45 min)
  * Histogram definitions: /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/phast/user/u300_PRM_mu_p.cc
  * Change input: vim /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/inputs/input_coral_phast.conf 
  * bash /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/commands/submit_coral_phast.sh
  * monitor: https://mon.e18.ph.tum.de/cmk/check_mk/dashboard.py?name=cluster

* Merge output: (12 min)
  * Change input: vim /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/inputs/input_merge_coralphast.conf
  * time bash /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/commands/command_merge_coralphast_autocount.sh

* Merge specific files:
  * Change input: vim /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/inputs/input_merge_coralphast_files.conf 
  * time bash /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/commands/command_merge_coralphast_files.sh 

* Analyze Coral+Phast:
  * Change input: vim /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/inputs/input_analyze_coralphast.conf 
  * time bash /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/commands/command_analyze_coralphast.sh 

---

* Compare AMBER Before & After Reconstruction:
  * Change input: vim /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/inputs/input_compare_amber_rec.conf 
  * time bash /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/commands/command_compare_amber_rec.sh 

* Compare McMule & AMBER after Reconstruction:
  * Change input: vim /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/inputs/input_compare_amber_rec.conf 
  * time bash /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/commands/command_compare_amber_rec.sh 


## Generate 4-Vectors with McMule
* If you want to Generate Events afterwards, only do 1 seed, but 2 xi cuts
* Userfiles (in userfiles/, Name in input_mcmule_gen4vecs.conf eintragen):
  * userfile.f95: volle Kinematik 0.0316-4 mrad, ohne Beamspread
  * userfile_AMBER_kinematic.f95: 0.316-2 mrad
  * userfile_beamspread.f95: wie userfile.f95, plus Gauss-Beamspread sigma/E0 = 3.8 % (Produktion ab 30.11.)
  * userfile_Ronly_Ecut1MeV.f95: Test mit Photon-Cut E_gamma > 1 MeV (nur R)
* pymule muss im PATH sein: export PATH=$HOME/.local/bin:$PATH
* inputstrings, Zeile fuer Zeile: Prozess (mp2mp) / Anzahl Seeds / xi-Cut / Ausgabeordner / Pieces (z.B. NLO0,R) / je Piece eine Statistik-Zeile (20000,25,80000,50)
* Change inputstrings: nano /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/inputstrings
* /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/commands/command_create.sh
* !!! Go into the newly created folder: nano mp2mp.toml
  * Fuer NLO0 und R, use:
    * mcmule = "/nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/mcmule-event-generator/build/src/mcmule"
  * Fuer other pieces use:
    * mcmule = "/nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/mcmule-devel/build/src/mcmule"
* correct xi cut in .menu file for NLO0 (automatically set to 1.0)
* Change input: vim /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/inputs/input_mcmule_gen4vecs.conf
* qsub /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/commands/submit_mcmule_gen4vecs.sh
  !!! Der Job liest input_mcmule_gen4vecs.conf erst beim Start: vor dem naechsten qsub warten, bis user.so im Ausgabeordner liegt

## Q2 Exact vs. Ultrarel. Limit
* Change input: vim /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/inputs/input_Q2approx_test.conf
* time /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/commands/command_Q2approx_test.sh
    
## Coral step
* Delete old output: grep -a -nE 'Number of Processed Events|events had been written|TTrackAppend|FATAL|double free' \
/tmp/ge93juy/coral_test/coral.log
* run: printf '0\n' | ./coral.exe /tmp/ge93juy/coral_test/test.opt \
  > /tmp/ge93juy/coral_test/coral.log 2>&1
* Check: grep -a -nE 'Number of Processed Events|events had been written|TTrackAppend|FATAL|double free' \
/tmp/ge93juy/coral_test/coral.log
* set number of events directly with:  sed -i 's/^events to read 100/events to read 0/' \
/tmp/ge93juy/coral_test/test.opt

## Good To Know
* AMBER PRM Geometrie (TGEANT: $TGEANT/share/prm_2022/alignment_prm.xml, alle Werte in mm):
  * Target / Vertex:  z = -3200
  * ECAL1:  x = -0.126, y = -3.207, z = 11074
  * ECAL2:  x = 450,    y = -3.968, z = 33252   <- relevant fuer Photonen
  * Abstand Vertex -> ECAL2: 33252 - (-3200) = 36452 mm = 36.452 m
  * Photon-Hit auf ECAL2 (gerade Linie, kein Feld): x = d*tan(th)*cos(phi), y = d*tan(th)*sin(phi), d = 36.452 m
    relativ zur ECAL2-Mitte: x - 450 mm, y + 3.968 mm
  * ECAL2-Akzeptanz (Modulkarte TGEANT share/dvcs_2016/calorimeter_dvcs2016.xml): aktive Flaeche x_rel +-1225.6 mm,
    y_rel +-919.2 mm; Strahlloch 10x10 Module = 383x383 mm bei x_rel = 0...383 mm, y_rel = +-191.5 mm (abgelenkter Strahl).
    Photonen (geradeaus) treffen bei x_rel ~ -450 mm -> praktisch alle auf Module. Branches: photonHitsECAL2, photonInECAL2Hole.
  * Tree-Verknuepfung Output <-> Photons ueber `entryInFile` (frueher `eventID`, umbenannt 03.12.2026).
  * Userfile d_detec: bis 25.11.2026 = 30 m, danach 36.452 m.
    Alte 4vec-Laeufe umrechnen: x5, y5 * 36.452/30 = * 1.21507 (Dichte dsigma/dx entsprechend / 1.21507)
* Connect to Windows: xfreerdp /v:TUPHE18-Pool36.e18.ph.tum.de /u:ge93juy /d:ads /dynamic-resolution
* shift + prnt for scrrenshot of an area saving to Pictures
* vim:
  * Nur speichern: :w
  * Speichern und schließen: :wq
  * Ohne Speichern schließen: :q!
  * Aus Insert-Mode raus: ESC
  * Alles Markieren und loeschen: ggVGd
  * Alles Markieren und kopieren: ggVGy
* check storage: df -h
  * specific  loc: v /nfs/freenas/tuph/e18/project/prm/mleibelt/
  * df -h /nfs/momos/user/mleibelt/
* Git:
  * Rebase: git add <datei>
git rebase --continue
git pull --rebase
* LATEX:
  * Bereinigen und neu kompilieren: latexmk -C
* TGEANT: 
  * Did you change .cc,.cpp,.hh code from TGEANT?
    * build newly: cd /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/TGEANT/build
    * make -j4
    * $TGEANT/build/bin/TGEANT /nfs/momos/user/mleibelt/TGEANT_runs/settings_Mary_root.xml
  * Beam settings file: /nfs/momos/user/mleibelt/TGEANT_runs/settings_Mary_root.xml
  * Header File:  nano src/simulation/beam/include/T4ROOTFileEvent.hh
* Terminal:
  * nautilus . &
  * kill process in terminal: kill -9 PID
  * reverse search: strg + r
  * start of line: strg + a
  * check on process status: top
  * leave status: q
  * tail worker* (check status worker files; if more lines needed: -n numberoflines)
  * head worker* (analogous to above but beginning)
* ctrl + / (mehrere Zeilen kommentiern)
* SERVER:
  * ssh -p 22222 ge93juy@login.e18.ph.tum.de
  * ssh themis.e18.ph.tum.de -o "VerifyHostKeyDNS=yes"
  * screen -r
  * ctr A+D
* Rename: F2
* Suche: F3
* Tastatur wechseln: Windows+spacebar




## Links:
* https://collab.dvb.bayern/spaces/TUMtuphe18/pages/608536905/E18+Alma+Server+Hardware
* https://collab.dvb.bayern/spaces/TUMtuphe18/pages/71864971/E18+Storage+Server
* https://collab.dvb.bayern/spaces/TUMtuphe18/pages/71864924/GridEngine
* https://collab.dvb.bayern/spaces/TUMtuphe18/pages/71864795/home


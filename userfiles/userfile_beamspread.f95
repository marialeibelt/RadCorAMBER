! Variant of userfile.f95 (2026-11-30): with Gaussian beam energy spread (production with beam spread).
module user
  use mcmule
  implicit none

  integer, parameter :: nrq = 18
  integer, parameter :: nrbins = 500
  
  real(kind=prec), parameter :: min_val(nrq) = (/ &
    0.031e-3_prec, 0._prec, -13e-3_prec, 0._prec, -pi, &    	      	! th3[rad], Emu[MeV], th5[rad], Eph[MeV], phi5[rad]
    -1._prec, &                                                	 	  ! costh3[]
    1._prec, &                                                  	  ! Qsq in MeV^2
    -0.5_prec,-0.5_prec, &                                        ! x5[m], y5[m]  (|th5| <~ 13.7 mrad at d = 36.452 m)
    -0.95_prec,-0.5_prec, &                                       ! x5rel[m], y5rel[m] (relative to ECAL2 centre)
    1._prec, &                                                    ! Qsqp in MeV^2 (from proton)
    0._prec, &                                                    ! th35[rad] (photon - outgoing muon)
    -4._prec, -7._prec, -7._prec, 0._prec, &                      ! log10: Eph[MeV], th5[rad], th35[rad], Qsq[MeV^2]
    85.e3_prec /)                                                 ! Ebeam[MeV] (lab, with beam spread)
  real(kind=prec), parameter :: max_val(nrq) = (/ &
    4.005e-3_prec, 101.e3_prec,  13.e-3_prec, 101.e3_prec,  pi, &   ! th3[rad], Emu[MeV], th5[rad], Eph[MeV], phi5[rad]
    1._prec, &                                                    	! costh3[]
    18.e4_prec, &	                                                 	! Qsq in MeV^2
    0.5_prec,0.5_prec, &                                          ! x5[m], y5[m]
    0.05_prec,0.5_prec, &                                         ! x5rel[m], y5rel[m]
    18.e4_prec, &                                                 ! Qsqp in MeV^2
    20.e-3_prec, &                                                ! th35[rad]
    5.1_prec, -1._prec, -1._prec, 5.3_prec, &                     ! log10: Eph, th5, th35, Qsq
    115.e3_prec /)                                                ! Ebeam[MeV]
    
  integer :: userdim = 2       !! two random numbers for the Gaussian beam spread (Box-Muller)
  integer :: namesLen = 12
  integer :: filenamesuffixLen = 10
  integer :: nq = nrq
  integer :: nbins = nrbins
  integer :: bin_kind = 0       !! 0 for d\sigma/dQ; +1 for Q d\sigma/dQ;

  ! ---- Beam energy spread (Gaussian) ----
  ! E0 = nominal beam energy, sig_rel = relative width sigma/E0.
  ! sig_rel = 3.8 %: Gaussian fit to the beam muons (particleFlag == 2, 396,873 muons) of the
  ! 100 GeV M2 muon beam file /nfs/freenas/tuph/e18/project/prm/nretza/old/Input/output_compass_mu100new.root
  ! (mean 99.99 GeV, fit sigma 3.79 GeV, rms 3.98 GeV, distribution slightly flatter than Gaussian and
  ! limited to ~88-112 GeV). For comparison: 3.7 % for the 160 GeV/c setting (IPAC 2021, THPAB143).
  real(kind=prec), parameter :: e0 = 100.e3_prec      ! MeV
  real(kind=prec), parameter :: sig_rel = 0.038_prec
  real(kind=prec) :: ebeam = 100.e3_prec              ! beam energy of the current event [MeV]

  contains

  subroutine FIX_MU
    musq = mM**2
  end subroutine FIX_MU

  subroutine INITUSER
    print*, "Welcome to Mary's McMule userfile <3"
    print*, " * 0.0316 < th_mu < 4.mrad"
    print*, " * no photon cut"
    print*, " * BEAM SPREAD: Gaussian, E0 = 100 GeV, sigma/E0 = ", sig_rel
    print*, " * d_detec = 36.452m"
    print*, " * Ethresh = 5._prec MeV"
    print*, " * Ththresh = 15._prec murad"
  
    call initflavour("mu-p", Mmu**2+Mproton**2+2*Mproton*100.e3)
  end subroutine INITUSER

  function QUANT(q1,q2,q3,q4,q5,q6,q7)
    real(kind=prec), intent(in) :: q1(4),q2(4),q3(4),q4(4),q5(4),q6(4),q7(4)
    real(kind=prec) :: ql1(4),ql2(4),ql3(4),ql4(4), ql5(4)
    real(kind=prec) :: thmu_low,thmu_up
    real(kind=prec) :: th3,costh3,q3perp,Emu
    real(kind=prec) :: q5perp,th5,phi5,Eph
    real(kind=prec) :: Qsq
    real(kind=prec) :: d_detec,x5,y5,x5rel,y5rel
    real(kind=prec) :: Qsqp,th35,cross35(3)
    real(kind=prec) :: logEph,logth5,logth35,logQsq
    real(kind=prec), parameter :: nolog = -99._prec  ! no photon (E=0): below every log histogram
    real(kind=prec) :: quant(nr_q)
    
    integer :: n_bands,i,offset_x,offset_y,last_hist_nr
    real(kind=prec) :: band_min, bin_width
    
    character(len=3) :: str_i    
    character(len=3) :: Qsq_window,thmu_window
  
    call fix_mu

    ! Proton rest frame / lab frame
    ql1 = boost_rf(q2,q1) ! muon in
    ql2 = boost_rf(q2,q2) ! proton in (ungenutzt)
    ql3 = boost_rf(q2,q3) ! muon out
    ql4 = boost_rf(q2,q4) ! proton out (ungenutzt)
    ql5 = boost_rf(q2,q5) ! photon
 
    d_detec = 36.452_prec  ! Target (z = -3.2 m) -> ECAL2 (z = 33.252 m) along beam axis
  
    ! Kinematische Variablen berechnen
    q3perp = sqrt(ql3(1)**2 + ql3(2)**2)
    th3    = atan2(q3perp, ql3(3))
    Emu    = ql3(4)
    costh3 = cos(th3)
    Qsq    = -sq(ql1-ql3)
  
    Eph    = ql5(4)
    q5perp = sqrt(ql5(1)**2 + ql5(2)**2)
    th5    = atan2(q5perp, ql5(3)) 
    phi5   = atan2(ql5(2), ql5(1))
    
    x5 = d_detec*tan(th5)*cos(phi5)
    y5 = d_detec*tan(th5)*sin(phi5) !>0 if phi5>0 and <0 if phi5<0

    ! Hit relative to ECAL2 centre (x = 450 mm, y = -3.968 mm)
    x5rel = x5 - 0.450_prec
    y5rel = y5 + 0.003968_prec

    ! Momentum transfer from the recoil proton
    Qsqp = -sq(ql2-ql4)

    ! Angle photon - outgoing muon (atan2 form: = 0 without photon, no NaN)
    cross35(1) = ql5(2)*ql3(3) - ql5(3)*ql3(2)
    cross35(2) = ql5(3)*ql3(1) - ql5(1)*ql3(3)
    cross35(3) = ql5(1)*ql3(2) - ql5(2)*ql3(1)
    th35 = atan2(sqrt(sum(cross35**2)), sum(ql5(1:3)*ql3(1:3)))

    ! log10 variables (Eph, th5, th35 in the lab frame)
    if (Eph > 0._prec) then
      logEph  = log10(Eph)
      logth5  = log10(max(th5, 1.e-30_prec))
      logth35 = log10(max(th35, 1.e-30_prec))
    else
      logEph = nolog; logth5 = nolog; logth35 = nolog
    endif
    logQsq = log10(max(Qsq, 1.e-30_prec))
  
    ! --- CUTS AUSWERTEN ---
    pass_cut = .true.

    thmu_low = 0.316e-4_prec
    thmu_up  = 4.000e-3_prec

    if ((th3.lt.thmu_low) .or. (th3.gt.thmu_up)) pass_cut = .false. 
   

    ! --- OBSERVABLE SPEICHERN ---
    names(1) = 'th3'
    quant(1) = th3
    names(2) = 'Emu'
    quant(2) = Emu
    names(3) = 'th5'
    quant(3) = th5
    names(4) = 'Eph'
    quant(4) = Eph
    names(5) = 'phi5'
    quant(5) = phi5
    names(6) = 'costh3'
    quant(6) = costh3
    names(7) = 'Qsq'
    quant(7) = Qsq
    
    names(8) = 'x5'
    quant(8) = x5
    names(9) = 'y5'
    quant(9) = y5
    names(10) = 'x5rel'
    quant(10) = x5rel
    names(11) = 'y5rel'
    quant(11) = y5rel
    names(12) = 'Qsqp'
    quant(12) = Qsqp
    names(13) = 'th35'
    quant(13) = th35
    names(14) = 'logEph'
    quant(14) = logEph
    names(15) = 'logth5'
    quant(15) = logth5
    names(16) = 'logth35'
    quant(16) = logth35
    names(17) = 'logQsq'
    quant(17) = logQsq
    names(18) = 'Ebeam'
    quant(18) = ql1(4)   ! incoming muon energy in the lab (proton rest frame)
    

  end function QUANT

  subroutine USEREVENT(X, NDIM)
    ! Gaussian beam energy spread, adapted from Marco's example
    ! (userfiles/examples/userevent_beamspread_example_marco.f95) for mu-p and the event-generator build.
    use integrands, only: fluxfac, xinormcut
    integer :: ndim
    real(kind=prec) :: x(ndim), z1

    ! Box-Muller: one standard normal number from two uniform numbers in (0,1)
    z1 = sqrt(-2._prec*log(max(x(1), 1.e-300_prec))) * cos(2._prec*pi*x(2))

    ebeam = e0 * (1._prec + sig_rel*z1)
    call initflavour("mu-p", Mmu**2+Mproton**2+2*Mproton*ebeam)
    fluxfac = 0.5_prec/sq_lambda(scms,Mmu,Mproton)
    ! FKS boundaries depend on s -> recompute for this event (xieik: virtual/F, xicut: R)
    xieik = xinormcut*(1._prec-(Mmu+Mproton)**2/scms)
    xicut = xinormcut*(1._prec-(Mmu+Mproton)**2/scms)
    userweight = 1._prec
  end subroutine USEREVENT

  FUNCTION EVENT_DISTANCE(Q1,Q2,Q3,Q4,Q5,Q6,Q7, P1,P2,P3,P4,P5,P6,P7)
  real (kind=prec), intent(in) :: q1(4),q2(4),q3(4),q4(4), q5(4),q6(4),q7(4)
  real (kind=prec), intent(in) :: p1(4),p2(4),p3(4),p4(4), p5(4),p6(4),p7(4)
  real (kind=prec) :: event_distance, Ediff, Thdiff, th3_q, th3_p, Ethresh, Ththresh
  real (kind=prec) :: q3perp, p3perp
  real (kind=prec) :: Q3lab(4), P3lab(4)

  q3lab = boost_rf(q2,q3)  ! outgoing lepton
  p3lab = boost_rf(p2,p3)  ! outgoing lepton
  q3perp = sqrt(q3lab(1)**2 + q3lab(2)**2)
  p3perp = sqrt(p3lab(1)**2 + p3lab(2)**2)

  th3_q = atan2(q3perp, q3lab(3))
  th3_p = atan2(p3perp, p3lab(3))

  Ediff = abs(q3lab(4)-p3lab(4))
  Thdiff = abs(th3_q - th3_p) *1e6! in μrad
  Ethresh = 5._prec
  Ththresh = 15._prec
  
  event_distance = sqrt((Ediff/Ethresh)**2 + (Thdiff/Ththresh)**2)

  END FUNCTION

end module user

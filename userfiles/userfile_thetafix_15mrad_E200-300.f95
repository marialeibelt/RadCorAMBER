! 200-300 MeV BAND copy of userfile_thetafix_10mrad_E95-105.f95 with TH0 = 15 mrad (Maria/Jan 23.12.2026); only ESOFT1/ESOFT2 (and TH0) differ.
! NARROW-BAND copy of userfile_thetafix_10mrad_soft.f95 (Maria 21.12.2026, after the meeting with Jan): only photons with
! 95 MeV <= E_gamma(lab) < 105 MeV pass (Maria 21.12.: 95-100 MeV was too narrow for VEGAS) (photon energy nearly fixed, like the muon angle). NO cut on the photon angle.
! Only ESOFT1/ESOFT2 and the extra lower cut on ESOFT1 differ from userfile_thetafix_10mrad_soft.f95.
! SOFT-ONLY copy of userfile_thetafix_10mrad.f95 (Maria 19.12.2026): identical, but pass_cut keeps only photons with
! ESOFT1 <= E_gamma(lab) < ESOFT2 (1-100 MeV). In the full run the soft histograms had ~16 % (median) bin errors because
! VEGAS puts its points where most of the cross section is (hard photons); with this cut all points go to the soft band.
! Side study "fixed theta_mu'" (Jan/Maria 18./19.12.2026, ToDo KW51 point 13; gets its own thesis chapter).
! Based on userfile.f95. Differences:
!  * outgoing muon angle fixed to a narrow window TH0 +- DTH (10 +- 0.1 mrad; DTH << 1/gamma = 1.06 mrad, so the
!    photon cones are not smeared). An exactly fixed angle has zero phase space (McMule integrates over phase space and
!    can only cut it), so a window is needed (Erkenntnisse KW51).
!  * NO cut on the muon azimuth: the cross section is symmetric around the beam axis, so instead of a phi window every
!    event is rotated around z such that the outgoing muon lies in the x-z plane (phi_mu' = 0). Exact, and every event
!    counts. Quantities th5x/th5y are the photon angles in this rotated frame (th5x = signed angle in the
!    scattering plane, "double humps" at 0 +- 1/gamma and TH0 +- 1/gamma). Unrotated quantities (th5, r5) = volcano.
!  * R only with a real photon E_gamma(lab) > 1 MeV (= photon sample of the production, eps = 1 MeV, run with
!    xi_c = 1e-5); this also removes all FKS counter-events (E_gamma = 0).
!  * fixed E_mu = 100 GeV (no beam file), as the other soft-photon studies.
!  * ring/volcano histograms three times (Maria 19.12.): all photons (> EPS), soft photons ESOFT1-ESOFT2 (1-100 MeV, where the
!    eikonal pattern holds) and photons the ECAL can see (> EVIS = 200 MeV). The first test run showed that ~85 % of the cross
!    section has E_gamma > 10 GeV (radiative tail at fixed angle), which would hide the soft-photon rings.
! The 3 mrad run uses userfile_thetafix_3mrad.f95 = this file with TH0 = 3 mrad.
module user
  use mcmule
  implicit none

  integer, parameter :: nrq = 24
  integer, parameter :: nrbins = 400

  real(kind=prec), parameter :: TH0 = 15.e-3_prec       ! fixed muon angle [rad]
  real(kind=prec), parameter :: DTH = 0.1e-3_prec      ! half width of the window [rad]
  real(kind=prec), parameter :: EPS = 1._prec          ! photon cut [MeV]
  real(kind=prec), parameter :: ESOFT1 = 200._prec, ESOFT2 = 300._prec ! photon-energy band [MeV]
  real(kind=prec), parameter :: EVIS = 200._prec       ! "visible in the ECAL" [MeV]

  real(kind=prec), parameter :: min_val(nrq) = (/ &
    TH0-DTH, 0._prec, 0._prec, 0._prec, -pi, &           ! th3[rad], Emu[MeV], th5[rad], Eph[MeV], phi5rel[rad]
    -5.e-3_prec, -5.e-3_prec, -5.e-3_prec, &             ! th5x, th5y, th5xslice [rad]
    0._prec, &                                           ! th35[rad] (photon - outgoing muon)
    0.5_prec*(TH0*1.e5_prec)**2, &                       ! Qsq [MeV^2]  (~ (p*TH0)^2)
    0._prec, -6._prec, -6._prec, &                       ! log10: Eph[MeV], th5[rad], th35[rad]
    0._prec, &                                           ! r5 = radial distance photon - beam axis at ECAL2 [m]
    0._prec, -5.e-3_prec, -5.e-3_prec, 0._prec, 0._prec, &   ! soft:    th5, th5x, th5xslice, th35, r5
    0._prec, -5.e-3_prec, -5.e-3_prec, 0._prec, 0._prec /)   ! visible: th5, th5x, th5xslice, th35, r5
  real(kind=prec), parameter :: max_val(nrq) = (/ &
    TH0+DTH, 101.e3_prec, 2._prec*TH0, 101.e3_prec, pi, &
    TH0+5.e-3_prec, 5.e-3_prec, TH0+5.e-3_prec, &
    10.e-3_prec, &
    1.5_prec*(TH0*1.e5_prec)**2, &
    5.1_prec, -1._prec, -1._prec, &
    36.452_prec*2._prec*TH0, &
    2._prec*TH0, TH0+5.e-3_prec, TH0+5.e-3_prec, 10.e-3_prec, 36.452_prec*2._prec*TH0, &
    2._prec*TH0, TH0+5.e-3_prec, TH0+5.e-3_prec, 10.e-3_prec, 36.452_prec*2._prec*TH0 /)

  integer :: userdim = 0
  integer :: namesLen = 12
  integer :: filenamesuffixLen = 10
  integer :: nq = nrq
  integer :: nbins = nrbins
  integer :: bin_kind = 0       !! 0 for d\sigma/dQ; +1 for Q d\sigma/dQ;

  contains

  subroutine FIX_MU
    musq = mM**2
  end subroutine FIX_MU

  subroutine INITUSER
    print*, "Welcome to Mary's McMule userfile <3  (fixed theta_mu' side study)"
    print*, " * theta_mu' window [mrad]: ", 1.e3_prec*(TH0-DTH), " - ", 1.e3_prec*(TH0+DTH)
    print*, " * no phi cut; photon angles also in the frame rotated to phi_mu' = 0"
    print*, " * PHOTON CUT: E_gamma(lab) > ", EPS, " MeV (R only)"
    print*, " * extra histograms: soft ", ESOFT1, "-", ESOFT2, " MeV, visible > ", EVIS, " MeV"
    print*, " * E_mu = 100 GeV fixed, d_detec = 36.452 m"

    call initflavour("mu-p", Mmu**2+Mproton**2+2*Mproton*100.e3)
  end subroutine INITUSER

  function QUANT(q1,q2,q3,q4,q5,q6,q7)
    real(kind=prec), intent(in) :: q1(4),q2(4),q3(4),q4(4),q5(4),q6(4),q7(4)
    real(kind=prec) :: ql1(4),ql2(4),ql3(4),ql4(4), ql5(4)
    real(kind=prec) :: th3,q3perp,Emu,phi3
    real(kind=prec) :: q5perp,th5,phi5,Eph,phi5rel
    real(kind=prec) :: px5r,py5r,th5x,th5y,th5x_slice
    real(kind=prec) :: Qsq,th35,cross35(3),r5
    real(kind=prec) :: logEph,logth5,logth35
    real(kind=prec) :: band(5), soft(5), vis(5)
    real(kind=prec), parameter :: d_detec = 36.452_prec   ! target (z = -3.2 m) -> ECAL2 (z = 33.252 m)
    real(kind=prec), parameter :: slice = 0.3e-3_prec     ! |th5y| < slice for th5xslice [rad]
    real(kind=prec) :: quant(nr_q)

    call fix_mu

    ql1 = boost_rf(q2,q1) ! muon in
    ql2 = boost_rf(q2,q2) ! proton in
    ql3 = boost_rf(q2,q3) ! muon out
    ql4 = boost_rf(q2,q4) ! proton out
    ql5 = boost_rf(q2,q5) ! photon

    q3perp = sqrt(ql3(1)**2 + ql3(2)**2)
    th3    = atan2(q3perp, ql3(3))
    phi3   = atan2(ql3(2), ql3(1))
    Emu    = ql3(4)
    Qsq    = -sq(ql1-ql3)

    Eph    = ql5(4)
    q5perp = sqrt(ql5(1)**2 + ql5(2)**2)
    th5    = atan2(q5perp, ql5(3))
    phi5   = atan2(ql5(2), ql5(1))
    phi5rel = modulo(phi5 - phi3 + pi, 2._prec*pi) - pi    ! photon azimuth relative to the muon

    ! rotate around z by -phi3: outgoing muon in the x-z plane (x > 0)
    px5r =  cos(phi3)*ql5(1) + sin(phi3)*ql5(2)
    py5r = -sin(phi3)*ql5(1) + cos(phi3)*ql5(2)
    th5x = atan2(px5r, ql5(3))          ! signed angle in the scattering plane
    th5y = atan2(py5r, ql5(3))          ! signed angle perpendicular to it
    if (abs(th5y) < slice) then
      th5x_slice = th5x                 ! only photons close to the scattering plane (keeps the hole at 0 visible)
    else
      th5x_slice = -1._prec             ! -> underflow
    endif

    r5 = d_detec*tan(th5)               ! radial distance from the beam axis at ECAL2 (volcano profile)

    cross35(1) = ql5(2)*ql3(3) - ql5(3)*ql3(2)
    cross35(2) = ql5(3)*ql3(1) - ql5(1)*ql3(3)
    cross35(3) = ql5(1)*ql3(2) - ql5(2)*ql3(1)
    th35 = atan2(sqrt(sum(cross35**2)), sum(ql5(1:3)*ql3(1:3)))

    if (Eph > 0._prec) then
      logEph  = log10(Eph)
      logth5  = log10(max(th5, 1.e-30_prec))
      logth35 = log10(max(th35, 1.e-30_prec))
    else
      logEph = -99._prec; logth5 = -99._prec; logth35 = -99._prec
    endif

    ! --- cuts ---
    pass_cut = .true.
    if ((th3 .lt. TH0-DTH) .or. (th3 .gt. TH0+DTH)) pass_cut = .false.
    if (Eph .lt. EPS) pass_cut = .false.          ! real photon above eps; removes counter-events
    if (Eph .lt. ESOFT1) pass_cut = .false.       ! BAND run: keep only 200-300 MeV photons
    if (Eph .ge. ESOFT2) pass_cut = .false.

    names(1) = 'th3'
    quant(1) = th3
    names(2) = 'Emu'
    quant(2) = Emu
    names(3) = 'th5'
    quant(3) = th5
    names(4) = 'Eph'
    quant(4) = Eph
    names(5) = 'phi5rel'
    quant(5) = phi5rel
    names(6) = 'th5x'
    quant(6) = th5x
    names(7) = 'th5y'
    quant(7) = th5y
    names(8) = 'th5xslice'
    quant(8) = th5x_slice
    names(9) = 'th35'
    quant(9) = th35
    names(10) = 'Qsq'
    quant(10) = Qsq
    names(11) = 'logEph'
    quant(11) = logEph
    names(12) = 'logth5'
    quant(12) = logth5
    names(13) = 'logth35'
    quant(13) = logth35
    names(14) = 'r5'
    quant(14) = r5

    ! same ring/volcano quantities for two photon-energy bands; outside the band -> -1 (underflow)
    band = (/ th5, th5x, th5x_slice, th35, r5 /)
    soft = -1._prec
    vis  = -1._prec
    if ((Eph .ge. ESOFT1) .and. (Eph .lt. ESOFT2)) soft = band
    if (Eph .ge. EVIS) vis = band
    if (abs(th5y) >= slice) then        ! slice only for photons close to the scattering plane
      soft(3) = -1._prec
      vis(3)  = -1._prec
    endif
    names(15) = 'th5_soft'
    quant(15) = soft(1)
    names(16) = 'th5x_soft'
    quant(16) = soft(2)
    names(17) = 'th5xsl_soft'
    quant(17) = soft(3)
    names(18) = 'th35_soft'
    quant(18) = soft(4)
    names(19) = 'r5_soft'
    quant(19) = soft(5)
    names(20) = 'th5_vis'
    quant(20) = vis(1)
    names(21) = 'th5x_vis'
    quant(21) = vis(2)
    names(22) = 'th5xsl_vis'
    quant(22) = vis(3)
    names(23) = 'th35_vis'
    quant(23) = vis(4)
    names(24) = 'r5_vis'
    quant(24) = vis(5)

  end function QUANT

  subroutine USEREVENT(X, NDIM)
    integer :: ndim
    real(kind=prec) :: x(ndim)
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

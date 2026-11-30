! Example from Marco (received 2026-11-30), kept as reference - NOT used in any run yet.
! Shows how USEREVENT in the userfile can add a Gaussian energy beam spread.
! Here: e-p, E0 = 50 MeV, sigma = 0.1 % of E0.
!
! Notes for adapting it to mu-p at AMBER (see meetings/2026-KW49_ToDo.md, point 1):
!  - userdim must be 2 (two random numbers x(1), x(2) for Box-Muller); our userfiles have userdim = 0.
!  - `ebeam` is not a McMule variable in our builds -> declare it in the userfile module.
!  - xieik1 / xieik2 do not exist in the mcmule-event-generator build (there: xieik, xicut, xicut1, xicut2).
!  - flavour "mu-p", masses Mmu / Mproton, E0 = 100e3 MeV; sigma still to be decided.
!  - with a beam spread, s changes per event -> lhe_to_root.cpp must boost CMS -> lab per event
!    (currently a fixed beta for E_beam = 100 GeV).

  SUBROUTINE USEREVENT(X, NDIM)
  use integrands, only: fluxfac, xinormcut, xinormcut1, xinormcut2
  integer :: ndim
  real(kind=prec) :: x(ndim), z1, z2
  real(kind=prec), parameter :: e0 = 50._prec
  real(kind=prec), parameter :: sig = e0 * 0.1e-2_prec

  ! using Box-Mueller algorithm to generate 2 normal numbers
  ! with mean=0 and sigma=1
  z1 = sqrt(-2*log(x(1))) * cos(2*pi*x(2))
  z2 = sqrt(-2*log(x(1))) * sin(2*pi*x(2))

  ebeam = e0 + sig * z1
  call initflavour("e-p", Mel**2+Mproton**2+2*Mproton*ebeam)
  fluxfac = 0.5/sq_lambda(scms,me,mm)
  xieik1 = xinormcut* (1.-(me+mm)**2/scms)
  xieik2 = xinormcut* (1.-(me+mm)**2/scms)
  xicut1 = xinormcut1*(1.-(me+mm)**2/scms)
  xicut2 = xinormcut2*(1.-(me+mm)**2/scms)
  userweight = 1.
  END SUBROUTINE USEREVENT

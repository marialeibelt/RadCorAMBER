! mcmule_oversample: McMule event generation with an oversampled R piece (test, 2026-12-03)
!
! Drop-in replacement for `mcmule --gen user.so` (same runcard on stdin), linked against the
! UNCHANGED libmcmule.so of the mcmule-event-generator build (cda91c8). McMule itself is not modified.
!
! The only difference to GENERATEMCMULE (src/mcmule_header.f95):
!   McMule gives every piece the fraction prob_i = |sigma_i| / sum_j |sigma_j| of the calls per iteration.
!   For mu-p, prob_R ~ 2e-5 -> only ~100 R calls per iteration. Here, prob of every piece whose name
!   ends in "R" is multiplied by the factor in the environment variable MCMULE_OVERSAMPLE_R and all
!   probs are renormalised to sum 1. Nothing else changes: each piece still gets int(ncall*prob_i) calls
!   and VEGAS weights each event with 1/prob_i (PREPARE_VEGAS: xjac = 1/prob), so the weighted
!   distributions stay physical; only the NUMBER of sampled R points grows.
!
! Build: Code/mcmule_oversample/build.sh
  PROGRAM MCMULE_OVERSAMPLE
  use mcmule
  implicit none

  integer :: ncall, itmx, nenter, initial_ran_seed, i, npieces
  real(kind=prec), allocatable :: dmax, unweight
  integer, allocatable :: ncallSub, store_temp
  character(len=900) :: arg, userfile, outfile
  character(len=900), dimension(10) :: infiles
  character(len=5) :: features
  logical :: exists

  userfile = "./user.so"
  i = 1
  do
    call get_command_argument(i, arg)
    if (len_trim(arg) == 0) exit
    select case(arg)
      case("--generate", "--gen", "-g")
        continue
      case default
        inquire(file=trim(arg), exist=exists)
        if(exists) userfile = trim(arg)
    end select
    i = i + 1
  enddo

  call load_quant(trim(userfile))

  read(5,*) nenter
  read(5,*) itmx
  read(5,*) initial_ran_seed
  read(5,*) npieces
  read(5,'(a)') outfile
  read(5,*) features

  do i=1,len_trim(features)
    select case(features(i:i))
      case('C')
        allocate(dmax)
        read(5,*) dmax
      case('S')
        allocate(ncallSub)
        read(5,*) ncallSub
        ncallSub = 1000 * ncallSub
      case('U')
        allocate(unweight)
        read(5,*) unweight
      case('V')
        verbosity = 1
      case('v')
        verbosity = 0
      case('T')
        allocate(store_temp)
        store_temp = 255
    end select
  enddo

  if (npieces > size(infiles)) stop 5
  do i = 1, npieces
    read(5,'(a)') infiles(i)
  enddo

  ncall = 1000*nenter

  call generate_oversampled(initial_ran_seed, ncall, itmx, outfile, infiles(1:npieces), &
    cell_radius=dmax, unweighting_efficiency=unweight, subsampling_calls=ncallSub, &
    store_intermediary=store_temp)

  CONTAINS

  SUBROUTINE GENERATE_OVERSAMPLED(initial_ran_seed, ncall, itmx, outfile, infiles, &
      cell_radius, subsampling_calls, unweighting_efficiency, store_intermediary)
  use integrands
  use mctools
  use vegas_m
  use generator
  use mcio
  implicit none
  integer, intent(in) :: initial_ran_seed, ncall, itmx
  character(len=*), intent(in) :: outfile
  character(len=900), dimension(:) :: infiles
  real(kind=prec), optional :: cell_radius
  integer, optional :: subsampling_calls
  real(kind=prec), optional :: unweighting_efficiency
  integer, optional :: store_intermediary

  type(generator_conf) :: config
  class(sampling_conf), allocatable, target :: sc
  integer :: i, npieces, ncall1, stat
  real(kind=prec) :: total, factor
  real(kind=prec), allocatable :: probs(:)
  character(len=100) :: env
  character(len=25) :: pname
  npieces = size(infiles)

  alpha = 1/137.035999084_prec
  ran_seed = initial_ran_seed

  config%ncall = ncall
  config%itmx = itmx

  if(present(cell_radius)) then
    config%cell_resampling = .true.
    if(cell_radius .lt. 0) then
      config%dmax = inf
    else
      config%dmax = cell_radius
    endif
    if(present(subsampling_calls)) then
      config%subsample = .true.
      config%ncallSub = subsampling_calls
    else
      config%subsample = .false.
    endif
  else
    config%cell_resampling = .false.
  endif

  if(present(unweighting_efficiency)) then
    config%unweighting = .true.
    if(0 < unweighting_efficiency .and. unweighting_efficiency < 1.) then
      config%tgteff = unweighting_efficiency
    else
      config%tgteff = -1.
    endif
  else
    config%unweighting = .false.
  endif

  if(present(store_intermediary)) then
    config%save_flags = store_intermediary
  else
    config%save_flags = 0
  endif
  call init_mcmule()

  allocate(config%configs(npieces))
  do i = 1, npieces
    call load_mcmule_state(trim(infiles(i)), sc)
    config%configs(i)%p = sc
  enddo

  config%ratio = 0.

  ! ---- oversampling of the R piece (the only change w.r.t. GENERATEMCMULE) ----
  factor = 1.
  call get_environment_variable("MCMULE_OVERSAMPLE_R", env, status=stat)
  if(stat == 0 .and. len_trim(env) > 0) read(env, *) factor

  allocate(probs(npieces))
  total = sum( (/( abs(config%configs(i)%p%avgi) , i=1,npieces )/) )
  do i = 1, npieces
    probs(i) = abs(config%configs(i)%p%avgi) / total
    pname = config%configs(i)%p%piece
    if(pname(len_trim(pname):len_trim(pname)) == 'R') probs(i) = probs(i) * factor
  enddo
  probs = probs / sum(probs)

  print*, "OVERSAMPLE: MCMULE_OVERSAMPLE_R = ", factor
  do i = 1, npieces
    write(*,'(A,A,A,ES12.5,A,ES12.5,A,I0)') " OVERSAMPLE: piece ", trim(config%configs(i)%p%piece), &
      "  prob(McMule) = ", abs(config%configs(i)%p%avgi) / total, "  prob(used) = ", probs(i), &
      "  calls/iteration = ", int(ncall * probs(i))
  enddo
  ! -----------------------------------------------------------------------------

  do i = 1, npieces
    config%configs(i)%p%prob = probs(i)
    ncall1 = int(ncall * config%configs(i)%p%prob)
    call config%configs(i)%p%prepare(ncall1, .true.)
    config%ratio = config%ratio + ncall1 * event_ratio(config%configs(i)%p%pcounter)
  enddo

  config%ratio = config%ratio / ncall

  call generate(trim(outfile), config, ran_seed)

  END SUBROUTINE GENERATE_OVERSAMPLED

  END PROGRAM MCMULE_OVERSAMPLE

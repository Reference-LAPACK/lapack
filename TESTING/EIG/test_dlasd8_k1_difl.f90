! Check that DLASD8 stays within DIFL(1:K) when K = 1 (issue #1555).
! DLASD6 always passes a longer array, so the SVD tests cannot see it.
program test_dlasd8_k1_difl
  use, intrinsic :: iso_fortran_env, only: dp => real64
  implicit none
  real(dp), parameter :: guard = -7.0_dp
  real(dp) :: d(1), z(1), vf(1), vl(1), difl(2), difr(1,2)
  real(dp) :: dsigma(1), work(3)
  integer :: icompq, info, failures
  external :: dlasd8

  failures = 0
  do icompq = 0, 1
    z = -2.0_dp
    vf = 1.0_dp
    vl = 1.0_dp
    dsigma = 0.0_dp
    d = guard
    difl = guard
    difr = guard
    call dlasd8(icompq, 1, d, z, vf, vl, difl, difr, 1, dsigma, work, info)
    if (info /= 0 .or. d(1) /= 2.0_dp .or. difl(1) /= 2.0_dp) &
      failures = failures + 1
    if (icompq == 1 .and. difr(1,2) /= 1.0_dp) failures = failures + 1
    if (difl(2) /= guard) then
      print '(a,i0)', 'DLASD8 wrote past DIFL(K), K = 1, ICOMPQ = ', icompq
      failures = failures + 1
    end if
  end do

  print '(a,i0)', 'DLASD8 K = 1 failures = ', failures
  if (failures /= 0) stop 1
end program

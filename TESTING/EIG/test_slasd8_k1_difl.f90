! Check that SLASD8 stays within DIFL(1:K) when K = 1 (issue #1555).
! SLASD6 always passes a longer array, so the SVD tests cannot see it.
program test_slasd8_k1_difl
  use, intrinsic :: iso_fortran_env, only: sp => real32
  implicit none
  real(sp), parameter :: guard = -7.0_sp
  real(sp) :: d(1), z(1), vf(1), vl(1), difl(2), difr(1,2)
  real(sp) :: dsigma(1), work(3)
  integer :: icompq, info, failures
  external :: slasd8

  failures = 0
  do icompq = 0, 1
    z = -2.0_sp
    vf = 1.0_sp
    vl = 1.0_sp
    dsigma = 0.0_sp
    d = guard
    difl = guard
    difr = guard
    call slasd8(icompq, 1, d, z, vf, vl, difl, difr, 1, dsigma, work, info)
    if (info /= 0 .or. d(1) /= 2.0_sp .or. difl(1) /= 2.0_sp) &
      failures = failures + 1
    if (icompq == 1 .and. difr(1,2) /= 1.0_sp) failures = failures + 1
    if (difl(2) /= guard) then
      print '(a,i0)', 'SLASD8 wrote past DIFL(K), K = 1, ICOMPQ = ', icompq
      failures = failures + 1
    end if
  end do

  print '(a,i0)', 'SLASD8 K = 1 failures = ', failures
  if (failures /= 0) stop 1
end program

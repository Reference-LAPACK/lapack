! SPDX-FileCopyrightText: The LAPACK Authors
! SPDX-License-Identifier: BSD-3-Clause
!
! Check that the ZLANxx norm functions return zero for an invalid NORM.
program test_zlan_invalid_norm
  use, intrinsic :: iso_fortran_env, only: dp => real64
  implicit none
  complex(dp) :: a(2,2), ap(3), z(2)
  real(dp) :: d(2), work(2), anorm
  real(dp), external :: zlangb, zlange, zlangt, zlanhb, zlanhe, zlanhf
  real(dp), external :: zlanhp, zlanhs, zlanht, zlansb, zlansp, zlansy
  real(dp), external :: zlantb, zlantp, zlantr
  integer :: failures

  failures = 0
  a = 7.5_dp
  ap = 7.5_dp
  z = 7.5_dp
  d = 7.5_dp

  anorm = zlangb('M', 2, 1, 0, a, 2, work)
  call check('ZLANGB', anorm, zlangb('X', 2, 1, 0, a, 2, work))
  anorm = zlange('M', 2, 2, a, 2, work)
  call check('ZLANGE', anorm, zlange('X', 2, 2, a, 2, work))
  anorm = zlangt('M', 2, z, z, z)
  call check('ZLANGT', anorm, zlangt('X', 2, z, z, z))
  anorm = zlanhb('M', 'U', 2, 1, a, 2, work)
  call check('ZLANHB', anorm, zlanhb('X', 'U', 2, 1, a, 2, work))
  anorm = zlanhe('M', 'U', 2, a, 2, work)
  call check('ZLANHE', anorm, zlanhe('X', 'U', 2, a, 2, work))
  anorm = zlanhf('M', 'N', 'U', 2, ap, work)
  call check('ZLANHF', anorm, zlanhf('X', 'N', 'U', 2, ap, work))
  anorm = zlanhp('M', 'U', 2, ap, work)
  call check('ZLANHP', anorm, zlanhp('X', 'U', 2, ap, work))
  anorm = zlanhs('M', 2, a, 2, work)
  call check('ZLANHS', anorm, zlanhs('X', 2, a, 2, work))
  anorm = zlanht('M', 2, d, z)
  call check('ZLANHT', anorm, zlanht('X', 2, d, z))
  anorm = zlansb('M', 'U', 2, 1, a, 2, work)
  call check('ZLANSB', anorm, zlansb('X', 'U', 2, 1, a, 2, work))
  anorm = zlansp('M', 'U', 2, ap, work)
  call check('ZLANSP', anorm, zlansp('X', 'U', 2, ap, work))
  anorm = zlansy('M', 'U', 2, a, 2, work)
  call check('ZLANSY', anorm, zlansy('X', 'U', 2, a, 2, work))
  anorm = zlantb('M', 'U', 'N', 2, 1, a, 2, work)
  call check('ZLANTB', anorm, zlantb('X', 'U', 'N', 2, 1, a, 2, work))
  anorm = zlantp('M', 'U', 'N', 2, ap, work)
  call check('ZLANTP', anorm, zlantp('X', 'U', 'N', 2, ap, work))
  anorm = zlantr('M', 'U', 'N', 2, 2, a, 2, work)
  call check('ZLANTR', anorm, zlantr('X', 'U', 'N', 2, 2, a, 2, work))

  if (failures /= 0) error stop 1
contains
  subroutine check(routine, valid, invalid)
    character(*), intent(in) :: routine
    real(dp), intent(in) :: valid, invalid

    if (valid /= 7.5_dp .or. invalid /= 0) then
      failures = failures + 1
      print *, routine, ' failed: ', valid, invalid
    end if
  end subroutine check
end program test_zlan_invalid_norm

! SPDX-FileCopyrightText: The LAPACK Authors
! SPDX-License-Identifier: BSD-3-Clause
!
! Check that the DLANxx norm functions return zero for an invalid NORM.
program test_dlan_invalid_norm
  use, intrinsic :: iso_fortran_env, only: dp => real64
  implicit none
  real(dp) :: a(2,2), ap(3), d(2), e(1), work(2), anorm
  real(dp), external :: dlangb, dlange, dlangt, dlanhs, dlansb, dlansf
  real(dp), external :: dlansp, dlanst, dlansy, dlantb, dlantp, dlantr
  integer :: failures

  failures = 0
  a = 7.5_dp
  ap = 7.5_dp
  d = 7.5_dp
  e = 7.5_dp

  anorm = dlangb('M', 2, 1, 0, a, 2, work)
  call check('DLANGB', anorm, dlangb('X', 2, 1, 0, a, 2, work))
  anorm = dlange('M', 2, 2, a, 2, work)
  call check('DLANGE', anorm, dlange('X', 2, 2, a, 2, work))
  anorm = dlangt('M', 2, e, d, e)
  call check('DLANGT', anorm, dlangt('X', 2, e, d, e))
  anorm = dlanhs('M', 2, a, 2, work)
  call check('DLANHS', anorm, dlanhs('X', 2, a, 2, work))
  anorm = dlansb('M', 'U', 2, 1, a, 2, work)
  call check('DLANSB', anorm, dlansb('X', 'U', 2, 1, a, 2, work))
  anorm = dlansf('M', 'N', 'U', 2, ap, work)
  call check('DLANSF', anorm, dlansf('X', 'N', 'U', 2, ap, work))
  anorm = dlansp('M', 'U', 2, ap, work)
  call check('DLANSP', anorm, dlansp('X', 'U', 2, ap, work))
  anorm = dlanst('M', 2, d, e)
  call check('DLANST', anorm, dlanst('X', 2, d, e))
  anorm = dlansy('M', 'U', 2, a, 2, work)
  call check('DLANSY', anorm, dlansy('X', 'U', 2, a, 2, work))
  anorm = dlantb('M', 'U', 'N', 2, 1, a, 2, work)
  call check('DLANTB', anorm, dlantb('X', 'U', 'N', 2, 1, a, 2, work))
  anorm = dlantp('M', 'U', 'N', 2, ap, work)
  call check('DLANTP', anorm, dlantp('X', 'U', 'N', 2, ap, work))
  anorm = dlantr('M', 'U', 'N', 2, 2, a, 2, work)
  call check('DLANTR', anorm, dlantr('X', 'U', 'N', 2, 2, a, 2, work))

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
end program test_dlan_invalid_norm

! SPDX-FileCopyrightText: The LAPACK Authors
! SPDX-License-Identifier: BSD-3-Clause
!
! Check that the SLANxx norm functions return zero for an invalid NORM.
program test_slan_invalid_norm
  use, intrinsic :: iso_fortran_env, only: sp => real32
  implicit none
  real(sp) :: a(2,2), ap(3), d(2), e(1), work(2), anorm
  real(sp), external :: slangb, slange, slangt, slanhs, slansb, slansf
  real(sp), external :: slansp, slanst, slansy, slantb, slantp, slantr
  integer :: failures

  failures = 0
  a = 7.5_sp
  ap = 7.5_sp
  d = 7.5_sp
  e = 7.5_sp

  anorm = slangb('M', 2, 1, 0, a, 2, work)
  call check('SLANGB', anorm, slangb('X', 2, 1, 0, a, 2, work))
  anorm = slange('M', 2, 2, a, 2, work)
  call check('SLANGE', anorm, slange('X', 2, 2, a, 2, work))
  anorm = slangt('M', 2, e, d, e)
  call check('SLANGT', anorm, slangt('X', 2, e, d, e))
  anorm = slanhs('M', 2, a, 2, work)
  call check('SLANHS', anorm, slanhs('X', 2, a, 2, work))
  anorm = slansb('M', 'U', 2, 1, a, 2, work)
  call check('SLANSB', anorm, slansb('X', 'U', 2, 1, a, 2, work))
  anorm = slansf('M', 'N', 'U', 2, ap, work)
  call check('SLANSF', anorm, slansf('X', 'N', 'U', 2, ap, work))
  anorm = slansp('M', 'U', 2, ap, work)
  call check('SLANSP', anorm, slansp('X', 'U', 2, ap, work))
  anorm = slanst('M', 2, d, e)
  call check('SLANST', anorm, slanst('X', 2, d, e))
  anorm = slansy('M', 'U', 2, a, 2, work)
  call check('SLANSY', anorm, slansy('X', 'U', 2, a, 2, work))
  anorm = slantb('M', 'U', 'N', 2, 1, a, 2, work)
  call check('SLANTB', anorm, slantb('X', 'U', 'N', 2, 1, a, 2, work))
  anorm = slantp('M', 'U', 'N', 2, ap, work)
  call check('SLANTP', anorm, slantp('X', 'U', 'N', 2, ap, work))
  anorm = slantr('M', 'U', 'N', 2, 2, a, 2, work)
  call check('SLANTR', anorm, slantr('X', 'U', 'N', 2, 2, a, 2, work))

  if (failures /= 0) error stop 1
contains
  subroutine check(routine, valid, invalid)
    character(*), intent(in) :: routine
    real(sp), intent(in) :: valid, invalid

    if (valid /= 7.5_sp .or. invalid /= 0) then
      failures = failures + 1
      print *, routine, ' failed: ', valid, invalid
    end if
  end subroutine check
end program test_slan_invalid_norm

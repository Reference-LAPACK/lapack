! SPDX-FileCopyrightText: The LAPACK Authors
! SPDX-License-Identifier: BSD-3-Clause
!
! Check that the CLANxx norm functions return zero for an invalid NORM.
program test_clan_invalid_norm
  use, intrinsic :: iso_fortran_env, only: sp => real32
  implicit none
  complex(sp) :: a(2,2), ap(3), z(2)
  real(sp) :: d(2), work(2), anorm
  real(sp), external :: clangb, clange, clangt, clanhb, clanhe, clanhf
  real(sp), external :: clanhp, clanhs, clanht, clansb, clansp, clansy
  real(sp), external :: clantb, clantp, clantr
  integer :: failures

  failures = 0
  a = 7.5_sp
  ap = 7.5_sp
  z = 7.5_sp
  d = 7.5_sp

  anorm = clangb('M', 2, 1, 0, a, 2, work)
  call check('CLANGB', anorm, clangb('X', 2, 1, 0, a, 2, work))
  anorm = clange('M', 2, 2, a, 2, work)
  call check('CLANGE', anorm, clange('X', 2, 2, a, 2, work))
  anorm = clangt('M', 2, z, z, z)
  call check('CLANGT', anorm, clangt('X', 2, z, z, z))
  anorm = clanhb('M', 'U', 2, 1, a, 2, work)
  call check('CLANHB', anorm, clanhb('X', 'U', 2, 1, a, 2, work))
  anorm = clanhe('M', 'U', 2, a, 2, work)
  call check('CLANHE', anorm, clanhe('X', 'U', 2, a, 2, work))
  anorm = clanhf('M', 'N', 'U', 2, ap, work)
  call check('CLANHF', anorm, clanhf('X', 'N', 'U', 2, ap, work))
  anorm = clanhp('M', 'U', 2, ap, work)
  call check('CLANHP', anorm, clanhp('X', 'U', 2, ap, work))
  anorm = clanhs('M', 2, a, 2, work)
  call check('CLANHS', anorm, clanhs('X', 2, a, 2, work))
  anorm = clanht('M', 2, d, z)
  call check('CLANHT', anorm, clanht('X', 2, d, z))
  anorm = clansb('M', 'U', 2, 1, a, 2, work)
  call check('CLANSB', anorm, clansb('X', 'U', 2, 1, a, 2, work))
  anorm = clansp('M', 'U', 2, ap, work)
  call check('CLANSP', anorm, clansp('X', 'U', 2, ap, work))
  anorm = clansy('M', 'U', 2, a, 2, work)
  call check('CLANSY', anorm, clansy('X', 'U', 2, a, 2, work))
  anorm = clantb('M', 'U', 'N', 2, 1, a, 2, work)
  call check('CLANTB', anorm, clantb('X', 'U', 'N', 2, 1, a, 2, work))
  anorm = clantp('M', 'U', 'N', 2, ap, work)
  call check('CLANTP', anorm, clantp('X', 'U', 'N', 2, ap, work))
  anorm = clantr('M', 'U', 'N', 2, 2, a, 2, work)
  call check('CLANTR', anorm, clantr('X', 'U', 'N', 2, 2, a, 2, work))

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
end program test_clan_invalid_norm

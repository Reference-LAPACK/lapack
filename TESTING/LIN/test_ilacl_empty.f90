! SPDX-FileCopyrightText: The LAPACK Authors
! SPDX-License-Identifier: BSD-3-Clause
!
! Check that ILACLC and ILACLR return 0 for a matrix without rows or
! columns and do not look at the memory around it. xLARF passes such a
! matrix when TAU is non-zero and V is zero (issues #1556 and #1558).
program test_ilacl_empty
  use, intrinsic :: iso_fortran_env, only: wp => real32
  implicit none
  complex(wp) :: a(3,3)
  integer, external :: ilaclc, ilaclr

  ! None of these matrices has an entry, so a non-zero result can only
  ! come from reading an entry of a that does not belong to the matrix.
  a = 1
  if (ilaclc(0, 1, a(2,2), 3) /= 0) error stop 1
  if (ilaclc(0, 2, a(2,2), 3) /= 0) error stop 2
  if (ilaclr(1, 0, a(2,2), 3) /= 0) error stop 3
  if (ilaclr(2, 0, a(2,2), 3) /= 0) error stop 4

  ! The same with only the entry before the matrix set.
  a(2,2) = 0
  if (ilaclc(0, 1, a(2,2), 3) /= 0) error stop 5
  if (ilaclr(1, 0, a(2,2), 3) /= 0) error stop 6

  if (ilaclc(2, 0, a(2,2), 3) /= 0) error stop 7
  if (ilaclr(0, 2, a(2,2), 3) /= 0) error stop 8
  if (ilaclc(0, 0, a(2,2), 3) /= 0) error stop 9
  if (ilaclr(0, 0, a(2,2), 3) /= 0) error stop 10

  ! Matrices with entries: the corner test, the scan, and all zeros.
  if (ilaclc(3, 3, a, 3) /= 3) error stop 11
  if (ilaclr(3, 3, a, 3) /= 3) error stop 12
  a = 0
  a(2,1) = 1
  if (ilaclc(3, 3, a, 3) /= 1) error stop 13
  if (ilaclr(3, 3, a, 3) /= 2) error stop 14
  a = 0
  if (ilaclc(3, 3, a, 3) /= 0) error stop 15
  if (ilaclr(3, 3, a, 3) /= 0) error stop 16
end program test_ilacl_empty

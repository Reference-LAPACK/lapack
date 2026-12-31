! SPDX-FileCopyrightText: The LAPACK Authors
! SPDX-License-Identifier: BSD-3-Clause
!
! Check that ILAZLC and ILAZLR return 0 for a matrix without rows or
! columns and do not look at the memory around it. xLARF passes such a
! matrix when TAU is non-zero and V is zero (issues #1556 and #1558).
program test_ilazl_empty
  use, intrinsic :: iso_fortran_env, only: wp => real64
  implicit none
  complex(wp) :: a(3,3)
  integer, external :: ilazlc, ilazlr

  ! None of these matrices has an entry, so a non-zero result can only
  ! come from reading an entry of a that does not belong to the matrix.
  a = 1
  if (ilazlc(0, 1, a(2,2), 3) /= 0) error stop 1
  if (ilazlc(0, 2, a(2,2), 3) /= 0) error stop 2
  if (ilazlr(1, 0, a(2,2), 3) /= 0) error stop 3
  if (ilazlr(2, 0, a(2,2), 3) /= 0) error stop 4

  ! The same with only the entry before the matrix set.
  a(2,2) = 0
  if (ilazlc(0, 1, a(2,2), 3) /= 0) error stop 5
  if (ilazlr(1, 0, a(2,2), 3) /= 0) error stop 6

  if (ilazlc(2, 0, a(2,2), 3) /= 0) error stop 7
  if (ilazlr(0, 2, a(2,2), 3) /= 0) error stop 8
  if (ilazlc(0, 0, a(2,2), 3) /= 0) error stop 9
  if (ilazlr(0, 0, a(2,2), 3) /= 0) error stop 10

  ! Matrices with entries: the corner test, the scan, and all zeros.
  if (ilazlc(3, 3, a, 3) /= 3) error stop 11
  if (ilazlr(3, 3, a, 3) /= 3) error stop 12
  a = 0
  a(2,1) = 1
  if (ilazlc(3, 3, a, 3) /= 1) error stop 13
  if (ilazlr(3, 3, a, 3) /= 2) error stop 14
  a = 0
  if (ilazlc(3, 3, a, 3) /= 0) error stop 15
  if (ilazlr(3, 3, a, 3) /= 0) error stop 16
end program test_ilazl_empty

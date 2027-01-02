! SLASDZ with JOB = 'S' for bidiagonal matrices whose smallest singular value
! is about 1/8 to 8 times SQRT(EPS) times the largest element.  It must leave
! the matrix as a whole to divide and conquer for the largest of these values,
! and must not do so for the smallest.  D and E must not change.
program test_slasdz_threshold
  use, intrinsic :: iso_fortran_env, only: wp => real32
  implicit none
  integer, parameter :: n = 60
  real(wp) :: d0(n), e0(n), d(n), e(n), s(n,4), w(n,8), eps
  integer :: i, k, failures
  logical :: done, ok
  external :: slasdz

  eps = epsilon(eps)/2
  failures = 0
  k = 316
  do i = -3, 3
    call fill()
    d0(17) = sqrt(eps)*2.0_wp**i
    e0(16:17) = e0(16:17)/64
    d = d0
    e = e0
    s = 0
    s(n,2) = 1
    call slasdz('S', 1, 25, n, d, e, s, w, done)
    ok = all(d == d0) .and. all(e == e0)
    if (i == -3) ok = ok .and. .not. done
    ! DONE alone can also mean that B was split into small blocks
    if (i == 3) ok = ok .and. done .and. all(s(1:n-1,1) == 0) .and. &
      s(n,4) == 1
    if (.not. ok) then
      failures = failures + 1
      print *, 'SLASDZ: wrong for I=', i, ' DONE=', done, ' splits:', &
        count(s(1:n-1,1) /= 0), ' D, E changed:', any(d /= d0), any(e /= e0)
    end if
  end do
  if (failures > 0) then
    print *, failures, ' failures'
    error stop 1
  end if
  print *, 'All tests of the threshold in SLASDZ passed'

contains

  subroutine fill()
    ! Numbers of both signs with absolute values between 1/2 and 1
    integer :: i
    do i = 1, n
      k = mod(k*171 + 11213, 53125)
      d0(i) = sign(1 + abs(2*real(k, wp)/53125 - 1), 2*real(k, wp)/53125 - 1)/2
      k = mod(k*171 + 11213, 53125)
      e0(i) = sign(1 + abs(2*real(k, wp)/53125 - 1), 2*real(k, wp)/53125 - 1)/2
    end do
  end subroutine
end program

! SBDSDC with COMPQ = 'I' for bidiagonal matrices whose small singular values
! need help from QR sweeps, or are close to where it is given.
! INFO must be 0, the singular values those of COMPQ = 'N' or known ones,
! U*S*VT = B, and U and VT orthogonal.  E, WORK, IWORK and the columns of U
! and VT have exactly the documented size, followed by elements that must not
! change.
program test_sbdsdc_small_values
  use, intrinsic :: iso_fortran_env, only: wp => real32
  implicit none
  integer, parameter :: nmax = 101, guard = 5
  real(wp) :: d0(nmax), e0(nmax), sx(nmax), eps, tol, a
  real(wp) :: x(26,26), tauq(26), taup(26), w(26*26)
  integer :: i, n, k, info, failures
  external :: sbdsdc, sgebrd

  eps = epsilon(eps)/2
  tol = sqrt(eps)
  failures = 0
  k = 316

  ! The matrix of issue #316, companion_demo(26) of EigTool, as in the test of
  ! SGESDD.  It is reduced only once, so that the values are comparable.
  n = 26
  x = 0
  x(1,1) = -real(n, wp)
  do i = 2, n
    x(1,i) = x(1,i-1)*real(n-i+1, wp)
    x(i,i-1) = 1
  end do
  call sgebrd(n, n, x, n, d0, e0, tauq, taup, w, size(w), info)
  if (info /= 0) failures = failures + 1
  call check(n, 'issue 316')

  ! Around SMLSIZ = 25, and where full divide and conquer is used
  do n = 24, 27
    call fill(n)
    call check(n, 'random')
  end do
  call fill(nmax)
  call check(nmax, 'random')

  ! The lower half deflates as a whole in the last step of divide and
  ! conquer.  Then SLASD3 has an empty block to multiply.
  call fill(53)
  e0(27) = 32*eps
  call check(53, 'deflation')

  ! The smallest singular value is about 1/8 to 8 times SQRT(EPS) times the
  ! largest element.  So SLASDZ leaves the matrix to divide and conquer for
  ! the largest of these values, and not for the smallest.
  do i = -3, 3
    call fill(60)
    d0(17) = tol*2.0_wp**i
    e0(16:17) = e0(16:17)/64
    call check(60, 'threshold')
  end do

  ! Graded, small elements first, last, in the middle and at both ends.
  ! The last one is not separated by the sweeps, so SLASDQ is used.
  do i = 1, 4
    call fill(nmax)
    call grade(1, nmax, i)
    call check(nmax, 'graded')
  end do

  ! B( n, n ) alone is a block, and another one is singular
  n = 60
  call fill(n)
  call grade(1, 40, 2)
  e0(40) = 0
  d0(50) = 0
  e0(n-1) = 0
  call check(n, 'decoupled')

  ! Close to underflow.  [a a; 0 a] has the singular values a*(SQRT(5)+-1)/2.
  n = 26
  a = 8*tiny(a)
  d0(1:n) = a
  e0(1:n) = 0
  e0(1:n:2) = a
  sx(1:n/2) = a*(sqrt(5.0_wp) + 1)/2
  sx(n/2+1:n) = a*(sqrt(5.0_wp) - 1)/2
  call check(n, 'tiny', sx(1:n))

  ! All singular values are 0
  d0(1:n) = 0
  e0(1:n) = 0
  call check(n, 'zero')

  if (failures > 0) then
    print *, failures, ' failures'
    error stop 1
  end if
  print *, 'All tests of small singular values from SBDSDC passed'

contains

  subroutine fill(n)
    ! Numbers of both signs with absolute values between 1/2 and 1
    integer, intent(in) :: n
    integer :: i
    do i = 1, n
      k = mod(k*171 + 11213, 53125)
      d0(i) = sign(1 + abs(2*real(k, wp)/53125 - 1), 2*real(k, wp)/53125 - 1)/2
      k = mod(k*171 + 11213, 53125)
      e0(i) = sign(1 + abs(2*real(k, wp)/53125 - 1), 2*real(k, wp)/53125 - 1)/2
    end do
  end subroutine

  subroutine grade(i1, i2, kind)
    integer, intent(in) :: i1, i2, kind
    integer :: i
    real(wp) :: x
    do i = i1, i2
      x = real(i-i1, wp)/real(i2-i1, wp)
      if (kind == 1) x = 1 - x
      if (kind == 3) x = 1 - abs(2*x - 1)
      if (kind == 4) x = abs(2*x - 1)
      d0(i) = d0(i)*eps**(1.4_wp*x)
      e0(i) = e0(i)*eps**(1.4_wp*x)
    end do
  end subroutine

  subroutine check(n, name, known)
    integer, intent(in) :: n
    character(*), intent(in) :: name
    real(wp), intent(in), optional :: known(n)
    real(wp), allocatable, dimension(:,:) :: b, c, u, vt, one
    real(wp), allocatable :: work(:)
    real(wp) :: d(n), e(n-1+guard), s(n), q(1), anorm, r(5)
    integer :: iwork(8*n+guard), iq(1), info, info0, i, j, ld
    character :: uplo
    logical :: valid, kept
    ld = n + guard
    allocate (b(n,n), c(n,n), u(ld,n), vt(ld,n), one(n,n))
    allocate (work(3*n*n+4*n+guard))
    one = 0
    do i = 1, n
      one(i,i) = 1
    end do
    do j = 1, 2
      uplo = 'UL'(j:j)
      b = 0
      do i = 1, n
        b(i,i) = d0(i)
        if (i < n .and. j == 1) b(i,i+1) = e0(i)
        if (i < n .and. j == 2) b(i+1,i) = e0(i)
      end do
      s = d0(1:n)
      e(1:n-1) = e0(1:n-1)
      u = -7
      vt = -7
      work = -7
      q = -7
      iq = -7
      call sbdsdc(uplo, 'N', n, s, e, u, ld, vt, ld, q, iq, work, iwork, info0)
      kept = all(work(4*n+1:) == -7) .and. all(u == -7) .and. all(vt == -7)
      if (info0 /= 0) then
        failures = failures + 1
        print '(5a,i4,a,i0)', 'SBDSDC N ', name, ' UPLO=', uplo, ' N=', n, &
          ' INFO=', info0
        cycle
      end if
      ! MAXVAL can skip a NaN.  So look for one here.
      valid = all(s >= 0) .and. all(s <= huge(eps)) .and. all(s(2:) <= s(:n-1))
      r(5) = 0
      if (present(known)) then
        r(5) = maxval(abs(s-known)/known)/tol
        s = known
      end if
      d = d0(1:n)
      e = -7
      e(1:n-1) = e0(1:n-1)
      work = -7
      iwork = -7
      call sbdsdc(uplo, 'I', n, d, e, u, ld, vt, ld, q, iq, work, iwork, info)
      if (info /= 0) then
        failures = failures + 1
        print '(5a,i4,a,i0)', 'SBDSDC I ', name, ' UPLO=', uplo, ' N=', n, &
          ' INFO=', info
        cycle
      end if
      kept = kept .and. all(e(n:) == -7) .and. all(work(3*n*n+4*n+1:) == -7) &
        .and. all(iwork(8*n+1:) == -7) .and. all(u(n+1:,:) == -7) &
        .and. all(vt(n+1:,:) == -7) .and. q(1) == -7 .and. iq(1) == -7
      valid = valid .and. all(d >= 0) .and. all(d <= huge(eps)) .and. &
        all(d(2:) <= d(:n-1)) .and. all(abs(u(1:n,:)) < 2) .and. &
        all(abs(vt(1:n,:)) < 2)
      anorm = s(1)
      if (anorm == 0) anorm = 1
      ! A value below the smallest normal number times the norm can be lost.
      r(1) = maxval(abs(d/anorm-s/anorm)/max(s/anorm, tiny(eps)/eps))/tol
      do i = 1, n
        c(:,i) = u(1:n,i)*(d(i)/anorm)
      end do
      r(2) = maxval(abs(matmul(c, vt(1:n,:)) - b/anorm))/(real(n, wp)*eps)
      r(3) = maxval(abs(matmul(transpose(u(1:n,:)), u(1:n,:)) - one)) &
        /(real(n, wp)*eps)
      r(4) = maxval(abs(matmul(vt(1:n,:), transpose(vt(1:n,:))) - one)) &
        /(real(n, wp)*eps)
      if (.not. valid .or. .not. kept .or. .not. all(r < 50)) then
        failures = failures + 1
        print '(5a,i4,2(a,l1),a,5es9.2)', 'SBDSDC ', name, ' UPLO=', uplo, &
          ' N=', n, ' valid=', valid, ' kept=', kept, &
          ' values, residual, U, VT, N:', r
      end if
      ! In parts of B that are decoupled, the vectors have exact zeros.
      if (name == 'decoupled') then
        if (mixed(40, u(1:n,:), transpose(vt(1:n,:))) .or. &
            mixed(n-1, u(1:n,:), transpose(vt(1:n,:)))) then
          failures = failures + 1
          print *, 'SBDSDC UPLO=', uplo, ': decoupled parts are mixed'
        end if
      end if
    end do
  end subroutine

  logical function mixed(k, u, v)
    ! Is a column of U or V not zero both above and below row K?
    integer, intent(in) :: k
    real(wp), intent(in) :: u(:,:), v(:,:)
    mixed = any(min(maxval(abs(u(:k,:)), 1), maxval(abs(u(k+1:,:)), 1)) > 0) &
      .or. any(min(maxval(abs(v(:k,:)), 1), maxval(abs(v(k+1:,:)), 1)) > 0)
  end function
end program

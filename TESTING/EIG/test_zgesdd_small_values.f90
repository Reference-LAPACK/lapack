! ZGESDD with singular vectors, for matrices with small singular values that
! had an error relative to the largest one (issue #316).  They must be those
! of JOBZ = 'N' or known ones, up to 50*EPS times the largest one where only
! ZGEBRD determines them.  A = U*S*VT, U and VT unitary, and where the
! matrix determines them, each value must belong to its own vectors.
program test_zgesdd_small_values
  use, intrinsic :: iso_fortran_env, only: wp => real64
  implicit none
  integer, parameter :: nmax = 60, mmax = 70, lwork = 5*mmax*mmax + 100*mmax
  real(wp), parameter :: small = 1.0e-20_wp
  character(20), parameter :: names(9) = [character(20) :: &
    'companion_demo(26)', 'bidiagonal', 'diag(1,small)', 'graded diagonal', &
    'small Jordan block', 'repeated column', 'graded columns', &
    'companion_demo(25)', 'zero matrix']
  complex(wp) :: a(mmax,mmax), b(mmax,mmax), c(mmax,mmax)
  complex(wp) :: u(mmax,mmax), vt(mmax,mmax), work(lwork)
  real(wp) :: s0(nmax), s(nmax), x(mmax,mmax), eps, rmin, r(5)
  real(wp) :: rwork(8*mmax*mmax)
  integer :: iwork(8*nmax), kind, shape, n, m, k, mu, kv, i, j, info, failures
  logical :: valid
  character :: jobz
  external :: zgesdd

  eps = epsilon(eps)/2
  failures = 0
  do kind = 1, 9
    n = 40
    x = 0
    select case (kind)
    case (1, 8)
      ! EigTool: compan(fliplr(1./factorial(0:n))), as in issue #316.
      ! Divide and conquer starts at 26.  The values are only compared up to
      ! 50*EPS*s0(1), which the wrong ones of the issue also meet.  They are
      ! guarded by test_dbdsdc_small_values.
      n = merge(26, 25, kind == 1)
      x(1,1) = -real(n, wp)
      do j = 2, n
        x(1,j) = x(1,j-1)*real(n-j+1, wp)
        x(j,j-1) = 1
      end do
    case (2)
      n = 30
      do i = 1, n
        x(i,i) = 10.0_wp**(1-i)
        if (i < n) x(i,i+1) = x(i,i)
      end do
    case (3)
      ! The covariance matrix of numpy issue 33679
      n = 32
      x(1,1) = 1
      do i = 2, n
        x(i,i) = small
      end do
    case (4)
      ! Equal to rounding error against 1, and not in decreasing order
      do i = 1, n
        x(i,i) = 1
      end do
      x(n-3,n-3) = small**2
      x(n-2,n-2) = small
      x(n-1,n-1) = small/100
      x(n,n) = small/10
    case (5)
      ! No order of the unit vectors gives these singular vectors
      do i = 1, n
        x(i,i) = merge(1.0_wp, small, i <= 5 .or. i > n-5)
        if (i > 5 .and. i < n-5) x(i,i+1) = small
      end do
    case (6)
      n = nmax
      call fill(n)
      x(:,n) = x(:,1)
    case (7)
      call fill(n)
      do j = 1, n
        x(:,j) = x(:,j)*small**(real(j-1, wp)/real(n-1, wp))
      end do
    end select

    ! Square, tall, and both transposed
    do shape = 1, 4
      m = merge(n, mmax, shape == 1 .or. shape == 3)
      c = x
      ! Rows and columns times numbers of absolute value 1
      do j = 1, n
        do i = 1, m
          c(i,j) = c(i,j)*cmplx(0.6_wp, 0.8_wp, wp)**(mod(i, 7) - mod(j, 5))
        end do
      end do
      k = n
      if (shape > 2) then
        c = transpose(c)
        k = m
        m = n
      end if
      ! Now C is M by K
      a = c
      call zgesdd('N', m, k, a, mmax, s0, u, mmax, vt, mmax, work, lwork, &
                  rwork, iwork, info)
      if (info /= 0) then
        print '(3a,2i3,a,i0)', 'ZGESDD JOBZ=N ', names(kind), ' M, N=', m, k, &
          ' INFO=', info
        failures = failures + 1
        cycle
      end if
      s(1:n) = s0(1:n)
      rmin = max(s0(1)*tiny(eps)/eps, tiny(eps))
      select case (kind)
      case (2)
        ! Computed in REAL(16)
        s0(n) = 1.81718902083504538e-30_wp
      case (3)
        s0(1:n) = small
        s0(1) = 1
      case (4)
        s0(1:n) = 1
        s0(n-3:n) = [small, small/10, small/100, small**2]
      case (1, 6:8)
        ! ZGEBRD changes each value by about EPS*s0(1), and not in the same
        ! way for each JOBZ.  So allow a difference of 50*EPS*s0(1).
        rmin = s0(1)*sqrt(eps)
      case (9)
        s0(1:n) = 0
      end select
      valid = all(s(1:n) >= 0) .and. all(s(2:n) <= s(1:n-1))
      if (.not. valid .or. .not. all(abs(s(1:n)-s0(1:n))/max(s0(1:n), rmin) &
                                     < 50*sqrt(eps))) then
        print '(4a,2i3)', 'ZGESDD JOBZ=N ', names(kind), ' wrong values,', &
          ' M, N=', m, k
        failures = failures + 1
      end if
      do i = 1, 3
        jobz = 'SAO'(i:i)
        a = c
        u = 0
        vt = 0
        call zgesdd(jobz, m, k, a, mmax, s, u, mmax, vt, mmax, work, lwork, &
                    rwork, iwork, info)
        if (info /= 0) then
          print '(5a,2i3,a,i0)', 'ZGESDD JOBZ=', jobz, ' ', names(kind), &
            ' M, N=', m, k, ' INFO=', info
          failures = failures + 1
          cycle
        end if
        if (jobz == 'O' .and. m >= k) u(1:m,1:n) = a(1:m,1:n)
        if (jobz == 'O' .and. m < k) vt(1:n,1:k) = a(1:n,1:k)
        ! U is M by MU and VT is KV by K
        mu = merge(m, n, jobz == 'A')
        kv = merge(k, n, jobz == 'A')
        ! MAXVAL and MAX can skip a NaN.  So look for one here.
        valid = all(s(1:n) >= 0) .and. all(s(1:n) <= huge(eps)) .and. &
          all(s(2:n) <= s(1:n-1)) .and. &
          all(abs(u(1:m,1:mu)) < 2) .and. all(abs(vt(1:kv,1:k)) < 2)
        r(1) = maxval(abs(s(1:n)-s0(1:n))/max(s0(1:n), rmin))/sqrt(eps)
        ! B = A*V - U*S
        b(1:m,1:kv) = matmul(c(1:m,1:k), conjg(transpose(vt(1:kv,1:k))))
        do j = 1, n
          b(1:m,j) = b(1:m,j) - s(j)*u(1:m,j)
        end do
        r(2) = maxval(abs(b(1:m,1:kv))) &
          /(max(s(1), tiny(eps))*real(mmax, wp)*eps)
        r(3) = orth(mu, matmul(conjg(transpose(u(1:m,1:mu))), u(1:m,1:mu)))
        r(4) = orth(kv, matmul(vt(1:kv,1:k), conjg(transpose(vt(1:kv,1:k)))))
        r(5) = 0
        if (kind >= 3 .and. kind <= 5) then
          do j = 1, n
            r(5) = max(r(5), maxval(abs(b(1:m,j)))/s(j))
          end do
        end if
        if (.not. valid .or. .not. all(r(1:4) < 50) .or. &
            .not. r(5) < 0.1_wp) then
          print '(5a,2i3,a,l1,a,5es9.2)', 'ZGESDD JOBZ=', jobz, ' ', &
            names(kind), ' M, N=', m, k, ' valid=', valid, &
            ' values, residual, U, VT, pairs:', r
          failures = failures + 1
        end if
      end do
    end do
  end do
  if (failures > 0) then
    print *, failures, ' failures'
    error stop 1
  end if
  print *, 'All tests of small singular values from ZGESDD passed'

contains

  subroutine fill(n)
    ! Numbers between -1 and 1 that are the same everywhere
    integer, intent(in) :: n
    integer :: i, j, k
    k = 316
    do j = 1, n
      do i = 1, mmax
        k = mod(k*171 + 11213, 53125)
        x(i,j) = 2*real(k, wp)/53125 - 1
      end do
    end do
  end subroutine

  function orth(n, g) result(q)
    integer, intent(in) :: n
    complex(wp), intent(in) :: g(n,n)
    real(wp) :: q
    integer :: i, j
    q = 0
    do j = 1, n
      do i = 1, n
        q = max(q, abs(g(i,j) - merge(1.0_wp, 0.0_wp, i == j)))
      end do
    end do
    q = q/(real(mmax, wp)*eps)
  end function
end program

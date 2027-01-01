! Regression test for CHBEV with KD >= N.  The documentation only asks
! for KD >= 0, but matrices that CHBEV has to scale were rejected by
! CLASCL, which required KD <= N-1.
program test_chbev_wide_band
  use, intrinsic :: iso_fortran_env, only: sp => real32
  implicit none
  integer, parameter :: n = 5, maxkd = 2*n + 1
  integer, parameter :: kds(3) = [n-1, n, maxkd]
  real(sp), parameter :: scales(3) = [2.0_sp**(-60), 1.0_sp, 2.0_sp**60]
  character, parameter :: uplos(2) = ['U', 'L']
  complex(sp) :: a(n,n)
  integer :: i, j, k, failures, nxerbla
  common /xercnt/ nxerbla
  external :: chbev, set_lapack_xerbla, count_xerbla

  call set_lapack_xerbla(count_xerbla)
  do j = 1, n
    do i = 1, j
      a(i,j) = cmplx(i, j, sp)/real(i+j, sp)
      a(j,i) = conjg(a(i,j))
    end do
    a(j,j) = real(j*j, sp)
  end do

  failures = 0
  do k = 1, size(kds)
    do j = 1, size(scales)
      do i = 1, size(uplos)
        call check(uplos(i), kds(k), scales(j))
      end do
    end do
  end do

  print '(a,i0)', 'CHBEV KD >= N failures = ', failures
  if (failures /= 0) stop 1

contains

  subroutine check(uplo, kd, scale)
    character, intent(in) :: uplo
    integer, intent(in) :: kd
    real(sp), intent(in) :: scale
    complex(sp) :: ab(maxkd+1,n), z(n,n), work(3*n)
    real(sp) :: w(n), res, rwork(3*n)
    integer :: i, j, info

    ! Entries outside the matrix must have no effect.
    ab = scale*1000
    do j = 1, n
      do i = 1, n
        if (uplo == 'U' .and. i <= j) ab(kd+1+i-j,j) = scale*a(i,j)
        if (uplo == 'L' .and. i >= j) ab(1+i-j,j) = scale*a(i,j)
      end do
    end do
    nxerbla = 0
    call chbev('V', uplo, n, kd, ab, maxkd+1, w, z, n, work, rwork, info)
    w = w/scale
    ! Sums, because MAXVAL and MAX may skip a NaN.
    res = sum(abs(matmul(a, z) - z*spread(w, 1, n)))
    res = res + sum(abs(matmul(conjg(transpose(z)), z) - identity()))
    if (info /= 0 .or. nxerbla /= 0 .or. &
        .not. res <= 100*n*epsilon(res)*maxval(abs(a))) then
      print '(3a,i0,a,es9.2,a,i0,a,es9.2)', 'UPLO=', uplo, ' KD=', kd, &
        ' scale=', scale, ' INFO=', info, ' residual=', res
      failures = failures + 1
    end if
  end subroutine

  function identity() result(eye)
    real(sp) :: eye(n,n)
    integer :: i
    eye = 0
    do i = 1, n
      eye(i,i) = 1
    end do
  end function

end program

! Counts the calls.  The default handler ends the program with exit
! status 0, which would hide a failure.
subroutine count_xerbla(srname, info)
  implicit none
  character*(*), intent(in) :: srname
  integer, intent(in) :: info
  integer :: nxerbla
  common /xercnt/ nxerbla

  print '(3a,i0)', 'unexpected XERBLA: ', trim(srname), ', argument ', info
  nxerbla = nxerbla + 1
end subroutine

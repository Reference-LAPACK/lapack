! Check scaled rotations with norms just below the overflow threshold.
program test_zlartg_scaling
  use, intrinsic :: iso_fortran_env, only: wp => real64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  real(wp), parameter :: one = 1.0_wp, limit = huge(one)
  real(wp) :: x, y

  ! x is one ulp below HUGE. The imaginary component raises the
  ! exact norm by about 0.77 ulp, so it rounds to HUGE.
  x = nearest(limit, -one)
  y = scale(1.75_wp * sqrt(epsilon(one)), maxexponent(one) - 1)
  call check(cmplx(one, 0, wp), cmplx(x, y, wp), cmplx(one, 0, wp))

  ! With a common scale, f2/h2 is subnormal in the cosine calculation.
  call check(cmplx(scale(2.25_wp, maxexponent(one) / 2 - 1), 0, wp), &
             cmplx(x, y, wp), cmplx(one, 0, wp))

  ! Both inputs are large. In units of spacing(HUGE), y is the
  ! integer part of sqrt(HUGE**2 - x**2) computed in exact arithmetic.
  x = scale(233.0_wp / 128, maxexponent(one) - 1)
  y = 3731368599032083.0_wp * spacing(limit)
  call check(cmplx(0, -x, wp), cmplx(y, 0, wp), cmplx(0, -one, wp))

contains
  subroutine check(f, g, phase)
    complex(wp), intent(in) :: f, g, phase
    complex(wp) :: r, s
    real(wp) :: c
    external :: zlartg

    call zlartg(f, g, c, s, r)
    if (.not. ieee_is_finite(real(r, wp)) .or. .not. ieee_is_finite(aimag(r))) &
      error stop 'nonfinite rotation result'
    if (abs(r / limit - phase) > 2 * epsilon(one)) error stop 'incorrect rotation result'
    if (.not. (abs(c**2 + abs(s)**2 - one) <= 4 * epsilon(one))) error stop 'nonunit rotation'
  end subroutine check
end program test_zlartg_scaling
